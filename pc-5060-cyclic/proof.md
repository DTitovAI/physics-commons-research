# Finiteness for cyclic and pyramidal central configurations with arbitrary positive masses

Denis Titov · Partial result for [PC-5060](https://openrsi.foundation/openrsi-physics/commons/p/PC-005060/)

## 1. Result

Fix $n$ labelled masses $m_i>0$, their sum $M$, and an exponent $p\ge 2$. Write $r_{ij}=|q_i-q_j|$ and $c=\sum_i m_i q_i/M$. Consider
$$
\sum_{j\ne i}m_j r_{ij}^{-p}(q_i-q_j)=\lambda(q_i-c),\qquad \lambda>0. \tag{1}
$$
The Newtonian exponent is $p=3$. Positions are distinct and similarity includes reflections. Call a planar configuration cyclic if it lies on a circle of finite positive radius. Its center may differ from $c$.

**Theorem.** For every such mass list and exponent the following statements hold.

1. For $n\ge3$ there are finitely many similarity classes of cyclic solutions. At each, the equilibrium functional with fixed multiplier below has positive definite second variation on the cyclic family modulo rigid motions.
2. For $n\ge4$ there are finitely many spatial classes with one point off a plane containing all the others (pyramids).
3. At a cyclic solution the central stress in (2) is positive semidefinite of rank $n-3$. No sequence of solutions spanning three dimensions can converge to such a solution, even with masses varying to strictly positive limits.

The first assertion concerns solutions of the full equations (1) lying on circles. The second variation allows the radius to change. Finiteness for general planar and spatial shapes remains open here. We make no uniqueness claim for a given cyclic order.

**Idea.** Use the vectors from the mass center as outward normals of an auxiliary polygon. Where a side disappears, three consecutive support lines concur. The field of the remaining vertices is strictly convex along the intervening circular arc. This first excludes additional null vectors of the stress. Minimizing the stress form on normalized support numbers gives its sign as well. An angular second variation then isolates the configurations.

## 2. The stress and a polygon with prescribed normals

Set $K=\lambda/M$. A dilation by factor $d$ multiplies $K$ by $d^{-p}$, so each similarity class has a representative with $K=1$. Keep $K$ explicit for the local argument. Define the symmetric matrix
$$
 (S z)_i=\sum_{j\ne i}m_i m_j(r_{ij}^{-p}-K)(z_i-z_j). \tag{2}
$$
Its kernel contains the constant column and the coordinate columns of the positions, by (1). Here the positions are cyclic, listed counterclockwise. Put $u_i=q_i-c$. Strict positivity of the masses puts $c$ in the interior of their polygon. Thus the directions of $u_i$ run once around the origin in order, with successive gaps strictly between zero and $\pi$. Indices in cyclic formulas are taken modulo $n$.

Let $J$ rotate by $+\pi/2$ and $d_i=\det(u_i,u_{i+1})>0$. For any real column $h$ let $v_i$ be the intersection of the lines
$$
 u_i\cdot v_i=h_i,\qquad u_{i+1}\cdot v_i=h_{i+1}.
$$
Write $v_i-v_{i-1}=(Hh)_i J u_i$. Solving the two-by-two systems gives
$$
 (Hh)_i=\frac{h_{i-1}}{d_{i-1}}+\frac{h_{i+1}}{d_i}
 -\frac{h_i}{|u_i|^2}\left(
 \frac{u_i\cdot u_{i-1}}{d_{i-1}}+\frac{u_i\cdot u_{i+1}}{d_i}\right). \tag{3}
$$
In particular $H$ is symmetric. Its kernel consists exactly of the columns $(u_i\cdot v)_i$ for constant vectors $v$, since $Hh=0$ means all intersections coincide. Also
$$
 (H\mathbf 1)_i =
 \frac{\det(u_i-u_{i-1},u_{i+1}-u_i)}{d_{i-1}d_i}>0.
$$
The last identity follows from (3) and strict convexity of the original polygon.

If $Hh\ge0$, all $v_j$ satisfy $u_i\cdot v_j\le h_i$ for every $i$. Indeed, starting at $v_i$, increments in that projection are $(Hh)_k\det(u_k,u_i)$ for successive $k=i+1,\ldots,i+n-1$. They are first nonpositive and then nonnegative, and the final projection at $v_{i-1}$ is the starting one. This argument allows zero sides and segments. When $(Hh)_i=0$, the point $v=v_{i-1}=v_i$ gives
$$
 z_j=h_j-u_j\cdot v\ge0,\qquad z_{i-1}=z_i=z_{i+1}=0,\qquad Sz=Sh. \tag{4}
$$

## 3. Strict inequality at a contact

For any $h$ put $F_i=(Sh)_i/m_i$. Suppose $Hh\ge0$, $Hh\ne0$, and $(Hh)_i=0$. Write the given circle as $q(\theta)=o+R(\cos\theta,\sin\theta)$ and unwrap the angles locally so $\theta_{i-1}<\theta_i<\theta_{i+1}$. These angles are about the **circle center** $o$, whereas the normals in (3) are based at the **mass center** $c$.

The nonnegative $z$ of (4) is nonzero. All indices with $z_j>0$ lie outside this closed arc. At its three marked points, $F$ equals the values of
$$
 K\sum_j m_j z_j-\sum_{j:z_j>0}m_j z_j\,|q(\theta)-q_j|^{-p}.
$$
For each contributing $j$ choose a representative of $\theta_j$ so $0<x=\theta-\theta_j<2\pi$ throughout the arc. For $f(x)=(2R\sin(x/2))^{-p}$,
$$
 f''(x)=\tfrac p4\, f(x)\big(\csc^2(x/2)+p\cot^2(x/2)\big)>0 .
$$
Hence for $\rho_i=(\theta_{i+1}-\theta_i)/(\theta_{i+1}-\theta_{i-1})$,
$$
 F_i>\rho_i F_{i-1}+(1-\rho_i)F_{i+1}. \tag{5}
$$
If $n=3$, a nonzero $z$ as in (4) is impossible, so no such contact occurs.

This proves the kernel assertion. Indeed, if $Sh=0$ and $h$ is outside the span of $\mathbf 1$ and the two coordinate columns, replace $h$ by
$$
 h-\left(\min_i\frac{(Hh)_i}{(H\mathbf 1)_i}\right)\mathbf 1 .
$$
Its new $Hh$ is nonnegative, has a zero, and cannot vanish identically. Now (5) contradicts $F=0$. The three known columns are independent.

## 4. Sign of the stress

Consider the set $Hh\ge0$, $m^T h=1$, modulo the two translations $h_i\mapsto h_i+u_i\cdot v$. These preserve the constraints and the objective $h^TSh$. The set is nonempty by the positive constant column. It is compact after choosing $v_1=0$ as a representative. Indeed the support inequalities give $h_i\ge0$ there, and $m_i>0$ supplies upper bounds. The slice is closed.

If the form had a negative direction, we could add a sufficiently large constant and normalize to get a negative value here. Let $h$ be a minimizer with $\kappa=h^TSh<0$. This is a minimizer on the original polyhedron too. Write $l=Hh$. Then $l\ne0$ since every element of $\ker H$ has mass mean zero. Whenever $(Hw)_i\ge0$ at all indices where $l_i=0$, the normalized vector
$$
 \frac{h+\epsilon w}{1+\epsilon m^T w}
$$
is feasible for small $\epsilon>0$. The right derivative of the objective gives
$$
 w^T(Sh-\kappa m)\ge0. \tag{6}
$$
For every $i$ with $l_i>0$ we can take the $i$th standard basis vector for $w$ since all off-diagonal entries of $H$ are nonnegative. Hence $F_i\ge\kappa$ at these indices.

Suppose a maximal run $I=\{a+1,\ldots,b-1\}$ of zeros of $l$ exists, with $l_a,l_b>0$ and indices unwrapped. There are at least two positive entries since $\sum_i l_i u_i=0$ by symmetry of $H$ and its kernel. At every interior index (5) holds. The minimum on the interval can only occur at an endpoint, so $F_i>\kappa$ on $I$.

Let $\phi_i$ be unwrapped angles of $u_i$ about the mass center. We have $\phi_b-\phi_a\le\pi$. Otherwise all vectors contributing to $\sum_i l_i u_i=0$ would lie in one open half-plane through the origin. Set
$$
 y_i=\det(u_a,u_i)\quad (i\in I), \qquad y_i=0\quad (i\notin I).
$$
This vector is strictly positive on $I$. The untruncated determinant column belongs to $\ker H$, is zero at $a$ and nonnegative at $b$. Therefore $(Hy)_i\le0$ on $I$ by (3), including equality when the end normals are antipodal. At every other zero of $l$, the stencil of $H$ misses $I$, so $(Hy)_i=0$. Thus $w=-y$ is allowed in (6). It gives
$$
 0\le -\sum_{i\in I} y_i m_i(F_i-\kappa)<0 .
$$
Consequently there are no zero entries of $l$. Then (6) allows $w=-\mathbf 1$, giving $0\le\kappa M<0$ since $S\mathbf 1=0$. This proves $S\succeq0$.

## 5. Isolation on the cyclic family

Use the functional
$$
 W_K=\sum_{i<j} m_i m_j \left(V_p(r_{ij})+\frac{K}{2}r_{ij}^2\right),\qquad
 V_p(r)=
 \begin{cases}r^{2-p}/(p-2)&p>2,\\ -\log r&p=2.\end{cases}
$$
Its ambient critical equation is (1). Work in the circle plane and use the circle center as origin. Keep the radius $R$ free. Write $x_i=q_i-o$ and consider the tangent
$$
 v_i=s x_i+t_i J x_i,\quad
 e_{ij}=\frac{(x_i-x_j)\cdot(v_i-v_j)}{r_{ij}^2}=s+g_{ij}.
$$
Thus $s$ is logarithmic radius velocity, $t_i$ is angular velocity, and $g_{ij}=\tfrac12\cot((\theta_i-\theta_j)/2)(t_i-t_j)$. Define
$$
 A_{ij}=m_i m_j r_{ij}^{2-p},\qquad B_{ij}=K m_i m_j r_{ij}^2.
$$
Use actual paths on the cyclic family, with radius $R\exp(s\tau)$ and angles $\theta_i+t_i\tau$. With $\ell_{ij}=\log r_{ij}$ the chord formula gives
$$
 \ell_{ij}'(0)=e_{ij},\qquad
 \ell_{ij}''(0)=-\frac{(t_i-t_j)^2}{4\sin^2((\theta_i-\theta_j)/2)}
 =-\frac{R^2}{r_{ij}^2}(t_i-t_j)^2. \tag{7}
$$
The first and second derivatives of the pair contribution to $W_K$ with respect to $\ell_{ij}$ are $B_{ij}-A_{ij}$ and $(p-2)A_{ij}+2B_{ij}$. The coefficient of $(t_i-t_j)^2$ produced by the first derivative times (7) is exactly $R^2 m_i m_j(r_{ij}^{-p}-K)$. Thus the second variation is
$$
 \boxed{\displaystyle Q=R^2 t^T S t+\sum_{i<j}\big((p-2)A_{ij}+2 B_{ij}\big)e_{ij}^2.} \tag{8}
$$
The coefficients in the pair sum are strictly positive, even at $p=2$. Thus equality requires every pair distance to be stationary. On a noncollinear triangle these velocities are an infinitesimal rigid motion (subtract the translation and rotation matching the first two vertices and use the two independent constraints on the third). The same holds at every remaining vertex by its distances to that triangle. So $v_i=d+\alpha Jx_i$ for some planar $d$ and scalar $\alpha$. Taking the dot product with $x_i$ gives $d\cdot x_i=sR^2$ for every $i$. Noncollinearity gives $d=0$, $s=0$, and then all $t_i=\alpha$.

Fixing one angle removes this one rotation. The positive definite Hessian in the remaining parameters makes the critical point isolated by the inverse function theorem. These parameters cover nearby cyclic shapes since three noncollinear points determine a circle smoothly.

## 6. From isolation to finiteness

Fix $K=1$ and $c=0$, so $\lambda=M$. For completeness we give the compactness argument.

If diameters diverge, divide each configuration by its diameter $D$. Pass to a convergent subsequence of the resulting bounded positions of diameter one. For each cluster of labels with the same limiting position, sum the original equations weighted by $m_i$ over that cluster. Internal forces cancel. External forces have magnitude $O(D^{1-p})$ for original diameter $D$. Divide the summed equations by $D$. Each limiting cluster position must be zero, contradicting diameter one.

If a collision occurs in a bounded limit, take a maximal cluster $C$ of at least two coalescing points and its current mass center $c_C$. Dot (1) with $m_i(q_i-c_C)$ and sum on $C$. The right side tends to zero, as do external terms because outside distances stay away from zero. The internal sum is $\sum_{i<j,\ i,j\in C}m_i m_j r_{ij}^{2-p}$, bounded away from zero for $p\ge2$. This is impossible.

A cyclic sequence might appear to allow a collinear limit as the circumradii diverge. We use the classical collinear eigenvalue argument of Conley (see the historical discussion by Albouy and Sun below). We include the consecutive-difference proof for our exponents. At a collinear solution order the distinct scalar coordinates $a_1<\cdots<a_n$. Let $L z$ have entries $\sum_{j\ne i}m_j r_{ij}^{-p}(z_i-z_j)$. Pass to consecutive differences $w_i=z_{i+1}-z_i$. Since $L$ kills constants, the differences of $Lz$ are $T w$ for a square matrix $T$. For $k<i$ the coefficient of $w_k$ in $(Lz)_{i+1}-(Lz)_i$ is
$$
 \sum_{j\le k}m_j\big(r_{i+1,j}^{-p}-r_{ij}^{-p}\big)<0.
$$
For $k>i$ it is $\sum_{j>k}m_j(r_{ij}^{-p}-r_{i+1,j}^{-p})<0$. All off-diagonal entries are strictly negative. Equation (1) supplies a positive eigenvector $w^*_i=a_{i+1}-a_i$ with eigenvalue $\lambda$. If $Tw=\lambda w$, subtract $w$ from $(\max_i w_i/w^*_i)w^*$. The difference is nonnegative with a zero component. The eigenvalue equation there forces every other component to vanish. Since $Sz=0$ implies $Lz=\lambda(z-\mathbf 1 m^Tz/M)$, it implies $Tw=\lambda w$. Thus $\ker S$ consists exactly of the affine functions of $a$.

This limiting kernel would have dimension two, impossible for a limit of matrices with kernel dimension at least three. Hence some triple stays noncollinear in the limit. Its limiting circle contains all vertices. A sequence of inequivalent cyclic solutions now contradicts isolation in Section 5. This proves finiteness.

## 7. Pyramids and separation from spatial configurations

Let the base plane be horizontal, and let label $0$ be the only point off the plane, with nonzero height $H_0$. For each base index $i$ the vertical component of (1) gives $r_{i0}^{-p}=K$ after cancelling $-m_0 H_0$. Thus the base lies on a circle about the projection of the apex. The apex terms drop out of the base stress equations, so the base is central with its own total mass and the same $K$. For $K=1$ each base of radius $R<1$ allows just the heights $\pm\sqrt{1-R^2}$ over its center. The apex equation also holds since every incident stress weight vanishes. The two heights are equivalent under the allowed reflections. The finite choice of apex label and Section 6 prove the second assertion. In fact the pyramid stress is the base stress with one zero row and column adjoined, of rank $n-4$. The Newtonian correspondence here is classical, see Yu and Zhu, Proposition 4.

Finally, an affinely three-dimensional solution has at least four independent kernel columns in (2). Along a converging sequence with distinct limiting points and positive limiting masses, $K$ is continuous by the identity $\sum A=\sum B$ from dilation (valid in every dimension). All minors expressing rank at most $n-4$ persist in the limit. This contradicts the cyclic rank $n-3$. Rigid motions and changes of units used to obtain convergence can be made before forming the matrices.

## 8. Scope and references

* The [PC-5060 statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005060/) includes planar and fully spatial shapes. [K. Liu and Y. Liu](https://arxiv.org/abs/2612.21783) address generic planar masses. Their introduction traces the unconditioned finiteness conjecture to Wintner (1941). The cyclic theorem here allows every positive mass tuple.
* [Cors, Hall and Roberts](https://mathcs.holycross.edu/~groberts/Papers/UniqueCoCircCC.pdf) and [Tibboel](https://arxiv.org/abs/1604.01107) study polygonal uniqueness with the circle centered at the center of mass. [Wu](https://hexagonmath.org/pdf/2611.00760v2) addresses the centered classification. The sign and isolation arguments here allow a displaced mass center.
* [Albouy and Sun](https://arxiv.org/abs/2512.00661) prove the five-body spectral ordering for planar noncollinear configurations. Here we assume cyclicity and allow any number of bodies. On the space of zero mass mean, the quadratic form of $S$ is the mass inner product with $L-\lambda I$. Sections 3–4 therefore put every other eigenvalue of $L$ on that space strictly above $\lambda$, leaving the two centered coordinate eigenvectors at $\lambda$. The same reference describes Moeckel’s counterexample to extending this spectral ordering to all planar configurations.
* For five bodies compare the preprints of [Tomar](https://arxiv.org/abs/2610.13100) for the plane and [Liu and Liu](https://arxiv.org/abs/2610.32751) for affine dimension three. The principal range here is larger body counts.
* The geometric reduction of pyramids follows [Yu and Zhu](https://arxiv.org/abs/1812.00200). [Deng and Hampton](https://doi.org/10.1137/22M1490788) discuss extensions of fixed subconfigurations under geometric restrictions. Here the base itself varies, and its finiteness is part of the proof.
