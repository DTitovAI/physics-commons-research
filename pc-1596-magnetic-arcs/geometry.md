# Magnetic chords, local index and contacts

We use the hypotheses of [PC-1596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1596). A foliation is meant topologically, with local product charts and each essential circle individually invariant. We do not need graph leaves, differentiability of the foliation, or a twist condition on the entire annulus. By reflection choose clockwise free motion and orient the boundary counterclockwise.

## 1. Two generating functions

Write $J(x,y)=(-y,x)$ and $x\wedge y=x_1y_2-x_2y_1$. Use the action length plus $(2r)^{-1}\int x\wedge dx$. Its unit speed equation is $\dot v=-Jv/r$. For distinct endpoints $X,Y$ at distance $d<2r$ put
$$
  \alpha=\arcsin(d/(2r)),\qquad
  w(d)=r(\alpha+\sin\alpha\cos\alpha).
$$
The actions, up to an additive constant on each branch, are
$$
 S_\sigma(X,Y)=\frac{X\wedge Y}{2r}+\sigma w(d),
 \qquad \sigma=+1\ \text{(short)},\quad -1\ \text{(long)}. \tag{1}
$$
Indeed the sector minus triangle contributes $-r(\alpha-\sin\alpha\cos\alpha)$ to the short arc action, and the long case replaces $\alpha$ by $\pi-\alpha$. In particular $w'(d)=\cos\alpha$. For boundary coordinate $x$ and position $X=X(x)$ use momentum $p=(v+JX/(2r))\cdot X'(x)$. It is a smooth local coordinate on inward states off tangency. First variation gives $p=-S_1$ at the start and $p'=S_2$ at the end, where subscripts differentiate in the chosen boundary coordinates. Reflection keeps exactly this tangential momentum. We use (1) only at and near transverse arcs lying inside between endpoints. Such arcs persist under small changes, by transversality at their ends and compactness away from them.

For a circle of radius $a>r$ and a counterclockwise polar step $\delta=2t$, $0<t<\pi/2$, write
$$
 s=\sin t,\quad c=\cos t,\quad D=\sqrt{r^2-a^2s^2}>0 .
$$
Both clockwise arcs are physical. Their initial directions relative to the positive tangent are $t+\alpha$ and $t+\pi-\alpha$ in $(0,\pi)$ since $\alpha>t$. Two distinct circles have at most two intersections. The same arcs are physical at tangencies to a disk contained in the table. If $L_\sigma(\delta)$ denotes (1) on this circle, and $B_\sigma$ is the partial derivative in one of the two independent radii at equality, then
$$
 B_\sigma=\frac{s(ac+\sigma D)}r>0,\qquad
 L_\sigma''=-\frac{\sigma a s(ac+\sigma D)^2}{2rD}.                    \tag{2}
$$
These follow by differentiating $a^2\sin\delta/(2r)+\sigma w(2as)$ and using $a^2c^2-D^2=a^2-r^2$. The two twists have opposite signs.

## 2. Why a nonconstant reduced action is an obstruction

Let $F$ be the collision map. A compact set of fixed points of $F^q$ isolated as a group in a relatively compact open set has index zero under the assumed foliation. Here is the local perturbation argument. Order the disjoint essential circles by nesting toward one chosen end of the annulus. The order is consistent on transverse arcs in small foliated rectangles. Indeed each circle separates the ends and crosses a local transversal from its lower to its upper side when oriented consistently. The orientations can be fixed by winding number. Equivalently, use product neighborhoods of the compact leaves. To see this last fact directly, follow a small transversal once around a leaf in finitely many boxes. The return germ is increasing. If it moved points arbitrarily close to the base, on an interval without fixed points the forward or backward iterates toward its nearer fixed end would give infinitely many intersections of a single compact embedded leaf accumulating on the transversal, which is impossible in a foliation chart. Thus the germ is the identity locally and these boxes give a product. This reasoning also works for a mere partition into invariant essential Jordan curves **if** it is a topological foliation as stipulated here.

In finitely many such boxes covering the compact fixed set, push a little in the positive transverse direction, with a nonnegative bump supported in each box and the positive regions covering the set. Compose the pushes after $F^q$. A point outside its original leaf can never return under subsequent pushes, and every original fixed point is moved. A nonfixed point staying on the same leaf was unchanged by the pushes. The perturbation can be arbitrarily small and joined to the original by scaling the pushes, preserving absence of fixed points on the boundary. The zero-index assertion follows by homotopy invariance of local degree. For a foliation by continuous disjoint graphs one can simply increase the momentum slightly on a compact neighborhood.

For a path of $q$ edges choose local boundary parameters for the vertices and fix the two endpoints at the same boundary point, with one turn in the lift. Solve stationarity of the sum of (1) at the internal vertices. Suppose we have a smooth family on an interval of initial parameters $\theta$, with invertible internal Hessian and nonzero mixed derivatives on all edges. Write $A(\theta)$ for the stationary sum and $p_0(\theta)$ for the starting momentum. Then
$$
 A'(\theta)=p_q-p_0 .
$$
The derivative of the final boundary parameter in the starting momentum is nonzero. Otherwise the resulting variation of intermediate vertices would be in the Dirichlet Hessian kernel, and the first edge with nonzero mixed derivative would force the initial momentum variation to vanish.

Consequently $A'$ cannot have opposite signs at two parameter values in this interval. On a compact subinterval with these endpoints take a thin strip about $p_0$. In local coordinates use final-minus-initial angle (subtracting one turn) as the second domain coordinate instead of $p-p_0$. Along its zero line the other displacement is $A'$. A rectangle with first displacement ranging from $-\epsilon$ to $\epsilon$ has nonzero degree for the displacement pair. Homotope the momentum displacement to its value on the zero line, then interpolate that value linearly between its endpoint values. Neither homotopy creates a boundary zero. This contradicts the previous paragraph. One takes an angular interval shorter than a full turn so this degree is in one chart, or uses the annular lift with exactly the indicated translate. In particular a periodic family over the circle must have **constant** stationary sum. No assertion about arbitrary rational leaves of a nontwist map is needed.

## 3. A geometric theorem with no smallness condition on the deformation

**Theorem A.** Suppose an open disk of radius $a$ contained in the table touches its boundary at all vertices of a regular $m$-gon, $m\ge3$. If
$$
                     a\sin(\pi/m)< r,
$$
total integrability implies that the table itself is this disk.

The radius satisfies $a\ge r_0(\gamma)>2r$ by nonuniqueness of the closest boundary point to its center. Use polar angles about this center, locally near the contact set. The contact points have the same normals as the disk. On a neighborhood of the contact directions the boundary sheet through them is a smooth radial graph $R(\theta)\ge a$. Indeed local polar projection is regular there, and on the compact contact set it is injective, so one may shrink the neighborhood to keep injectivity. No global star-shapedness is required.

Let $E$ be the closed set of rotations giving all $m$ contacts. At any one of them use long arcs on all edges. The regular polygon is stationary at internal vertices. With endpoint variations zero the internal second variation is
$$
 L_-''\sum_{j=0}^{m-1}(h_{j+1}-h_j)^2+
 2B_-\sum_{j=1}^{m-1} R''(\theta_j)h_j^2>0
$$
for any nonzero variation, by (2) and the minimum property. The mixed derivatives are $-L_-''\ne0$. Thus the stationary path with endpoints fixed continues for starting angles near $E$. To work near any one component of $E$, take the solution near the regular polygon in angular displacement coordinates. Compactness and the common invertible Hessian bound give existence and local uniqueness in a uniform small ball there, so the local solutions agree.

For these nearby paths the action is at least $mL_-(2\pi/m)$. Indeed first decrease both radii on every edge to $a$ at the actual angular step. Each decrease of a nonminimal radius strictly decreases that action by (2) and continuity. Then use strict convexity of $L_-$ near the regular step and the sum $2\pi$ of the steps. Equality forces all the contacts and all equal steps. Conversely for nearby rotations in $E$ the regular path is the locally unique one.

If $E$ is proper, a connected component is a point or closed arc with complementary points arbitrarily close beyond both ends. Enclose it in a slightly larger interval of continuation with endpoints outside $E$. The action dips below both endpoint values, forcing both derivative signs, forbidden by Section 2. Hence $E$ is the entire circle and simplicity finishes the proof. In fact any nondisk satisfying the contact hypothesis remains nonfoliated under sufficiently small smooth perturbations, by persistence of the two strict signs and the local Dirichlet solutions.

In particular a table invariant under a rotation of order $m$ satisfies the contact hypothesis for the largest disk about that center, provided the displayed strict inequality holds. The center is interior by the fixed point theorem on the closed Jordan disk and freeness of a nonidentity rotation on its boundary (an orientation preserving finite-order circle homeomorphism with a fixed point is the identity).
