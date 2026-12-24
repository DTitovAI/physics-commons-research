# 3. A change on a tube with bounded cost

This section concerns the **original** Gibbs measure. Only the trials in section 4 use auxiliary noise. Fix a dyadic integer $R$ with $1\le R\le\sqrt b$. The estimates below are uniform on this range. We use the local change idea of [Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684). To reach the larger scale we interpolate a color field using transverse transports. A bound for a single long transport to an anchor would give too much action cost if used at every edge.

## 3.1. Local coordinates

Take $(x,y,z,t)$ with $t$ time. Work in
$$
 [0,8R]\times[-2R,6R]^3
$$
with the local tree based at the least corner, following axes in the listed order. Transform to this tree gauge. For a straight coordinate segment inside the box the transported product in this gauge differs from $I$ in root mean square by at most $C\sqrt{R/b}$. Indeed, remove the offsets of all later coordinates in reverse order, one at a time. The two connectors at each step are tree paths. What remains at the end is an identity tree segment. Each difference is bounded by one rectangular defect from (3) with both sides at most $8R$. Plaquette and loop defects in this norm are gauge invariant.

Write $v=(y,z,t)$ and put
$$
 u(q)=(1-\operatorname{dist}(q,[0,R-1])/R)_+,\qquad
 w(v)=u(y)u(z)u(t).
$$
Use the set $S$ of positive $x$ links with $3R\le x<6R$ and $w(v)>0$. This is disjoint from the tree. The tree gauge and every transverse edge are fixed by the exterior of $S$. Throughout, a link transports vectors at the head back to the tail, and $\operatorname{Ad}V(B)=VBV^*$.

## 3.2. Transverse interpolation

At each such $x$, separately, let $B$ be a single traceless Hermitian matrix, initially $\|B\|\le1$. Construct a family $B_{x,v}$ depending linearly on this same $B$, using only the exterior. Suppress the $x$ subscript. On the coarsest transverse grid of spacing $8R$ assign $B$ to the eight corners. Bisect the spacing repeatedly down to one. At a vertex $v$ of the new grid of spacing $s$, use the old value in each already aligned coordinate and the two nearest old coordinate locations with equal probabilities in each midpoint coordinate, independently. For each chosen old vertex $a$, bring its matrix to $v$ by the adjoint action along the coordinate path from $v$ to $a$ in a fixed order. Average. This leaves the old grid unchanged, retains traceless Hermiticity and gives $\|B_v\|\le1$ pointwise.

For a grid edge let $V(v,v')$ be the straight transverse product, and define
$$
 D_s=\max_{v,v'}\|B_v-\operatorname{Ad}V(v,v')B_{v'}\|_2,
$$
with the maximum over neighbors of spacing $s$, for given $x,B$. Then
$$
 D_{8R}\le C\sqrt{R/b},\qquad
 D_s\le\tfrac12 D_{2s}+C\sqrt{s/b},\qquad
 D_s\le C\sqrt{s/b}. \tag{8}
$$
The first bound follows from section 3.1. Here are details of the factor one half. Orient a fine edge from the endpoint aligned in its axis to the midpoint in that axis. First reorder each interpolation path to take that axis first. Each adjacent swap costs at most $C\sqrt{s/b}$ in the adjoint action on any possibly random matrix of norm at most one, by (3) and the pointwise bound $2\|U-V\|$ for the difference of the actions. There are at most two swaps per path. Couple the choices in the other coordinates at the two endpoints identically. After transport across the edge, the midpoint's branch back to the aligned endpoint cancels half of its interpolant exactly by backtracking. The other branch traverses a full $2s$ segment and then the other coordinates. Move the full segment past those coordinates at cost at most two $2s$ by $s$ rectangles. The remaining difference is a common transport of an old edge discrepancy with weight one half. Take root mean square, then the maximum. The last bound follows by summing the geometric series of ratio $1/\sqrt2$ after division by $\sqrt{s/b}$.

In addition,
$$
 \max_v\|B_v-B\|_2\le C(1+\log R)\sqrt{R/b}. \tag{9}
$$
At each refinement compare with the constant $B$, using at most three straight segments in the local tree gauge, as in section 3.1. Iteration gives (9). All bounds apply with a supremum over the unit ball **inside** the root mean square at a specified vertex or edge, by expanding in a fixed orthonormal basis of the eight real directions. No maximum over a growing set of sites is placed inside the expectation.

## 3.3. Uniform local measure comparison

Set $F_v=w(v) B_v$ at each active layer, zero off the transverse support, and $a=3R\sqrt b$. Change the $x$ links of $S$ by
$$
                 U_v(h)=\exp(ih F_v/a)\,U_v .
$$
All other links stay fixed. In the original gauge these are still left multiplications conditional on the exterior. For fixed $B,h$ this has inverse parameter $-h$ and preserves the conditional Haar reference measure.

Let $A(h)$ denote $b$ times the sum of real traces of the affected plaquettes at these new links, with no partition function term. For one such face with parallel links $U_v,U_{v'}$ let $V$ be the transverse link from $v$ to $v'$ at the tail layer and $V_1$ its counterpart at the head layer. With the real Hilbert–Schmidt inner product put
$$
 X=(U_v V_1 U_{v'}^*)^*,\qquad Y=V^*,\qquad
 L D=i(D F_v-F_{v'}D)/a .
$$
The changed real trace is $\langle X,e^{hL}Y\rangle$, $L$ is skew-adjoint, and $\|X-Y\|=\|I-U_p\|$. Its absolute second derivative is bounded for every $h$ by $\|LX\|\|LY\|$. For unit $B$,
$$
 \|LY\|\le a^{-1}(R^{-1}+\|B_v-\operatorname{Ad}V B_{v'}\|),
 \qquad
 \|LX\|\le\|LY\|+2a^{-1}\|I-U_p\|.
$$
Both ends are inside the interpolation box even at the boundary of the support. Using (8), the plaquette estimate and the finite basis observation, the sum of the face bounds multiplied by $b$, with unit-ball suprema, gives a nonnegative $J$ such that
$$
 \sup_h |A''(h)|\le J\|B\|^2,\qquad
 \mathbb E J\le C b R^4 a^{-2}(R^{-2}+1/b)\le C.
$$
The first derivative at zero is a linear functional $\ell(B)$. Conditional Haar invariance makes the integral of $\exp A(h)$ constant. Differentiate twice for each basis direction, valid on the finite compact fiber. This gives $\mathbb E\ell(B)^2=-\mathbb E A''(0)$ in each direction and $\mathbb E\|\ell\|^2\le C$.

By Markov's inequality there is a fixed bound on $J$ and $\|\ell\|$ on a common event of probability at least $7/8$. Fix a sufficiently small constant $\delta>0$. On this event, for every $\|B\|\le3$ and $0\le h\le\delta$,
$$
                  \exp(A(h)-A(0))\ge 1/2 . \tag{10}
$$
All constants are uniform in $R,b$ and the choice of direct periodic limit. This is a bound on the image density relative to the starting density on the good event. It will be used by change of variables only for finitely many fixed directions.

[Trials and response](4-trials.md)
