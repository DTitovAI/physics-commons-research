# Solidity of trivalent circumdisk coverings via a shared directional derivative

## 1. Statement

**Theorem (computer-assisted, partial result for [PC-15166](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15166)).** Let an edge-to-edge, vertex-transitive tiling of the hyperbolic plane by regular geodesic polygons have sorted face orders $(p,q,r)$ at each vertex, with at least two orders distinct. The covering by the closed circumdisks is solid in each of the following ranges.

* $4\le p\le12$ and $p<q=r$.
* $p=q\in\{8,10,12\}$ and $q<r$.
* $p<q<r$, with $q\ge Q_p$ where
$$
 (p,Q_p)=(4,30),(6,20),(8,20),(10,12),(12,14).
$$

More precisely, every relocation of finitely many disks at fixed radii that preserves coverage restores the very same collection, ignoring labels. There is no small-motion or patch-size assumption.

[Submission 13885](https://github.com/OpenRSI-Foundation/physics-commons/issues/13885) treated packings for every profile and coverings for $p\ge13$. Together these statements give solidity in both questions whenever **$p\ge10$**, plus the indicated further classes. The current theorem concerns coverings alone and has its own proof below.

The geometric restrictions are $1/p+1/q+1/r<1/2$, even repeated order in the two-order case, and three even orders in the distinct case. Indeed the neighbors of any face alternate between the two other entries of the triple if these differ. Thus the two proofs together leave at most the following **25 one-parameter families** outside their coverage.

* $(3,N,N)$ for even $N\ge14$, and $(6,6,N)$ for $N>6$.
* $(4,q,N)$ for even $6\le q\le28$, $(6,q,N)$ for even $8\le q\le18$, and $(8,q,N)$ for even $10\le q\le18$, in all three cases with even $N>q$ and the strict reciprocal inequality.

These are infinite families. This count describes the scope of these two arguments. It makes no claim about sharpness, or priority for individual profiles already accessible by other methods. See [sources](sources.md) and the [local obstruction](review.md).

## 2. Geometry and finite differences

Use curvature $-1$ and write $2t$ for the common side length, $U=\sinh t$, $H=\pi/2$. For a disk belonging to an order $n$ put
$$
 x=\pi/n,\quad s=\sin^2 x,\quad C=\cosh R=\frac{\sqrt{U^2+s}}{\sin x},\quad
 b=C^{-2},\quad a=\sqrt{1-b},\quad
 d_n=\arctan(C\tan x).
$$
The triangle with corners at the face center, side midpoint and vertex gives the formula for the circumradius $R$ and the half exterior turn $d_n$. The three turns sum to $H$, giving the strict reciprocal inequality. Each turn increases with $U$ and exceeds $\arctan U$, so the root is unique with $0<U<1/\sqrt3$. At fixed $U$ the orders are distinguished by both radii and turns.

Use cells minimizing
$$
 f_i(X)=\cosh\operatorname{dist}(P_i,X)/C_i
$$
for the current centers $P_i$. In the hyperboloid model the comparisons are linear. In a common Klein chart they are affine after a common positive rescaling. Neighboring original sites tie at both ends of the edge and have the correct strict ordering on either side, by the common perpendicular through its midpoint. To compare with any other original face, take a generic segment from that face to the point in question. At each crossing the next function is smaller at the endpoint, since a comparison line can only be crossed once. Limits handle ties. Thus the original cells are the faces.

In a covering the minimum is at most one. Each cell is in its disk. Only finitely many disks meet a compact set, and outside the union of the old and new moved disks the diagram agrees with the original. Keep the positive-area cells, merging identical functions and ignoring ties with no interior. They are bounded convex polygons. A third distinct affine function tied along an open edge would make one of the three a convex combination of the others, precluding a strict region for it. Consequently edges have two cells, and true vertices have degrees $j\ge3$.

All differences below cancel the common exterior, or equivalently use a common cutoff in the unchanged diagram. Write $k$ for the actual side count and $m$ for the number of disks losing a cell, including duplicate copies. With $T=\sum_v(j_v-3)$ in the changed diagram, Euler's identity and incidence counting give
$$
 \Delta F=-m,\qquad \Delta E=-3m-T,\qquad
 \Delta\sum k=-6m-2T,\qquad
 \Delta\sum_v(j_v-2)=-2m.
 \tag{1}
$$
Indeed $2\Delta E=3\Delta V+T$ and $\Delta V-\Delta E=m$. Missing cells are assigned their own original orders.

For each corner let $y$ be the half exterior turn and $\psi$ the Euclidean half exterior turn in the Klein chart centered at **that cell's site**. Then
$$
 \sum_{\rm cell} y=\pi+\tfrac12\operatorname{area},\quad
 \sum_{\rm cell}\psi=\pi,\quad
 \sum_{v} y=(j_v-2)H
 \tag{2}
$$
where the last sum runs over corners at one vertex. These identities use Gauss–Bonnet, Euclidean turning, and the interior angle sum at a vertex. They hold even for sites outside their cells.

## 3. A global comparison

Attach a number $\beta_n$ to each original order, and let $B=\beta_p+\beta_q+\beta_r$ with multiplicity. Choose $D>0$, $\alpha\ge0$. Some cells with $k>n$ will be marked. Each cell has constants $W>0,c$ depending on its order and side-count class. Require
$$
 \pi W+kc\le n(d_n+\beta_n)+D(k-n)-6\alpha\,{\bf1}_{\rm marked},
 \qquad n(d_n+\beta_n-D)-\pi+6D>2B.
 \tag{3}
$$
At a trivalent vertex incident to $h$ marked cells set $e_v=\binom h2$. Else set $e_v=0$. The required local comparison is
$$
 \sum_{i\text{ at }v}(W_i\psi_i+c_i-y_i)
 \ \ge\ (j_v-2)B-2D(j_v-3)-\alpha e_v.
 \tag{4}
$$
We will have equality on the original diagram and strict inequality at every higher degree and every trivalent vertex incident to a marked cell.

If there are $M$ marked cells, $\sum e_v\le6M$. Every pair counted shares a side, and each side has at most two ends. The adjacency graph on the marked cells is finite, simple and planar. Convexity prevents two different shared sides between a pair, and the graph can be drawn via interior points and side midpoints. Thus it has at most $3M$ edges, also for $M<3$.

Sum the left side of (4) and take its difference from the original. By (2), (3), cancellation of areas and (1), the change is at most
$$
 -2DT-6\alpha M-\sum_{\rm missing}\big[n(d_n+\beta_n-D)-\pi+6D\big].
$$
Here the original contribution of each cell is $n\beta_n$ and the change of $\sum(k-n)$ on present cells is $-6m-2T+\sum_{\rm missing} n$. On the other hand (4) gives a lower bound $-2mB-2DT-6\alpha M$. Hence $m=0$ and equality holds throughout. This excludes all higher degrees and marked cells. The equality analysis for the remaining cells is completed in Section 6.

## 4. Coupling two corners at a common side

### 4.1 Turning and supporting slopes

At a corner $Z$ let $L=\cosh\operatorname{dist}(P,Z)\le C$. Put $g_L(y)=\arctan(\tan y/L)$ on $(-H,H)$ with the continuous increasing lift satisfying $g_L(y+\pi)=g_L(y)+\pi$. The Klein radial coordinate is $\tanh\operatorname{dist}(P,Z)$, so its radial and transverse length scales are $L^{-2}$ and $L^{-1}$. Thus angles of tangent directions measured from the transverse direction transform by $g_L$. At the center take any transverse direction.

The arc from incoming to outgoing tangent has half length $y\in(0,H)$ and midpoint offset $m_0$ from transverse, reduced modulo $\pi$ to $[-H,H]$. Thus
$$
 \psi=\tfrac12[g_L(m_0+y)-g_L(m_0-y)]\ \ge\ g_L(y)\ \ge\ g_C(y).
 \tag{5}
$$
The derivative $g'_L$ is even and increases on $[0,H]$. The displayed difference is even in $m_0$ and nondecreasing for $0\le m_0\le H$, since $\sin^2(m_0+y)-\sin^2(m_0-y)=\sin(2m_0)\sin(2y)$. At equality in both bounds $L=C>1$ and $m_0=0$.

For $\mu>0$ write
$$
 P_i(\mu)=\max_{0\le y\le H}(\mu y-W_i g_{C_i}(y)),\qquad
 J_i=W_i\psi_i-\mu y_i+P_i(\mu)\ge0.
$$
With $w=W/C$ the derivative $Wg'_C(y)=w/(1-a^2\sin^2 y)$ increases strictly. We only evaluate at $w>\mu b$. The unique maximizer is given by
$$
 t_i=a_i\sin y_i^*=\sqrt{(1-w_i/\mu)_+}.
 \tag{6}
$$
In particular at the standard weight $W=C/(1+U^2)$ and $\mu=1$, one has $y^*=d_n$, $g_C(d_n)=\pi/n$ and $P(1)=d_n-W\pi/n$.

### 4.2 Two estimates for an oblique turn

Use the following refinement only at a trivalent vertex when **all three** weights satisfy $W_i\ge\mu$. Call a corner aligned if $|m_0|\le\min(y,H-y)$. Its two inclinations $\delta=y\pm m_0$ are in $[0,H]$ and sum to $2y$. Their $g_L$ values sum to $2\psi$. Associate each inclination to the corresponding tangent ray, taking angles modulo $\pi$.

On a ray with unit tangent $\tau$ there is a shared scalar
$$
 z=|\partial_\tau\log f_i(Z)|=\sqrt{1-L_i^{-2}}\sin\delta_i.
 \tag{7}
$$
Indeed the differential of the distance is the radial component and the functions agree all along the side. At a site the derivative of the log is zero. This argument allows for opposite choices of the ray orientation in the two cells.

At fixed $0\le z\le a$ the allowed inclinations satisfy $\delta\ge\arcsin(z/a)$. Along this constraint
$$
 \cos g_L(\delta)=\frac{\cos\delta}{\sqrt{1-z^2}},\qquad
 \frac{d}{d\delta}g_L(\delta)=\frac{\sin\delta}{\sqrt{\sin^2\delta-z^2}}=L.
$$
Thus $Wg_L(\delta)-\mu\delta$ is smallest at $\delta=\arcsin(z/a)$ with $L=C$. For $z=0$, either $\delta=0$ or $L=1$, giving the same conclusion. Write
$$
 K_i(z)=P_i(\mu)+W_i g_{C_i}(\arcsin(z/a_i))-\mu\arcsin(z/a_i)\ \ge0.
$$
For an aligned corner $J_i\ge[K_i(z)+K_i(z')]/2$ using its two rays.

If a corner is unaligned, (5) and monotonicity in the offset give
$$
 \psi\ge
 \begin{cases}
 g_C(2y)/2 & y\le H/2,\\
 [H+g_C(2y-H)]/2 & y\ge H/2 .
 \end{cases}
$$
In either case $J_i\ge P_i(\mu)/2$, since $W_i\ge\mu$. Consequently in all cases
$$
 \sum_{i=1}^3 J_i\ \ge\ 
 L_*=\min\left\{\tfrac12\min_i P_i(\mu),\
 \tfrac12\sum_{i<j}\min_{0\le z\le\min(a_i,a_j)}
 [K_i(z)+K_j(z)]\right\}.
 \tag{8}
$$
This is the step using compatibility across adjacent polygons. The two rays at a corner need not have the same $z$. No claim of geometric realizability is made for independent minimizers in (8).

### 4.3 A lower bound that avoids subtracting close angles

For each pair one may always take zero. To improve this take both $t_i,t_j$ from (6) strictly below both upper endpoints. Since
$$
 K_i'(z)=\frac{w_i/(1-z^2)-\mu}{\sqrt{a_i^2-z^2}},
$$
a minimizer lies between $t_i,t_j$. At any such minimizer its square $v$ satisfies
$$
 v=\left(1-\frac{w_i l_i+w_j l_j}{\mu(l_i+l_j)}\right)_+,\qquad
 l_k=(a_k^2-v)^{-1/2}.
 \tag{9}
$$
For an interior minimum this is stationarity. At zero the right derivative must be nonnegative, which gives the positive-part convention. Iteratively intersecting interval bounds with the right side retains every minimizer. There is no uniqueness assumption.

For $t=t_i$, $X=(t+2z)/3$, one has
$$
 K_i(z)\ge
 \frac{\mu(z-t)^2(2t+z)}{3(1-X^2)\sqrt{a_i^2-X^2}}.
 \tag{10}
$$
Integrate from the minimizing $t$, where $K_i(t)=0$. The absolute derivative is $\mu|s-t|(s+t)/[(1-s^2)\sqrt{a_i^2-s^2}]$ along the interval of integration, or at least this if $t=0$ and $w_i>\mu$. The factor after $\mu |s-t|$ is convex on the interval, by its nonnegative power series. The mass of $|s-t|\,ds$ is $(z-t)^2/2$ and its barycenter is $X$. Jensen's inequality gives (10), also valid by continuity at $z=t$.

## 5. Assigning the coefficients

For $s=\sin^2 x$ define
$$
 A(U,s)=\arctan\frac{\sqrt{U^2+s}}{\sqrt{1-s}}-
 \frac{\sqrt{U^2+s}}{1+U^2}\frac{x}{\sin x},\qquad
 A(U,0)=\arctan U-\frac{U}{1+U^2}.
$$
At the standard weight this is $P(1)$. It is also $Q_n'(n)$ where $Q_n(k)=k\arctan(C\tan(\pi/k))-\pi$ with the disk held fixed.

**Separate orders.** Take $D=A(U,s_r)$, $\beta_r=0$. Order $r$ always uses the standard weight and $c=D$. For each smaller order $n$ choose $\beta_n\ge0$. When $k\le n$ the cell uses the standard weight and $c=A(U,s_n)+\beta_n>D$. These choices imply the first bound (3). For smaller orders with $k>n$ mark the cell and use
$$
 \lambda=1-\frac{\sigma}{10}\left(1-\frac{\sin(\pi/(n+1))}{\sin(\pi/n)}\right),\qquad
 W=\frac{C}{1+\lambda^2 U^2},\qquad
 c=\frac{n(d_n+\beta_n)+D-\pi W-6\alpha}{n+1}.
 \tag{11}
$$
The certificate chooses $\sigma$ separately for the two smaller orders where needed, checks $0<\lambda<1$ and requires $c<D$. The bound (3) then holds with equality at $n+1$ and strictly above.

**Two large orders grouped.** For $(p,M)=(4,120),(6,60),(8,48),(10,48),(12,48)$ and $r\ge q\ge M$ take $D=A(U,0)$, $\beta_q=\beta_r=0$. Use the rule for smaller orders just given for order $p$. Orders $n\ge M$ are never marked. For $k\le n$ they use the standard weight and $c=P(1)=A(U,s_n)>D$. For $k>n$ take
$$
 \lambda=\frac{\sin(\pi/(n+1))}{\sin(\pi/n)},\quad
 W=\frac{C}{1+\lambda^2 U^2},\quad c=P(1).
$$
Here the maximizing turn in (6) at $\mu=1$ is $\arctan(C\tan(\pi/(n+1)))$. Thus $\pi W+(n+1)c=Q_n(n+1)+\pi$ and $c=Q_n'(n+1)$. We give details for the strict inequality
$$
 Q_n'(n+1)<Q_n(n+1)-Q_n(n)<D. \tag{12}
$$

For $x=\pi/n<0.1$ differentiation yields
$$
 \partial_x A(U,\sin^2 x)=\frac{U^2}{(1+U^2)\sqrt{U^2+\sin^2 x}}
 \left[\sin x-\frac{\sin x-x\cos x}{\sin^2 x}\right].
$$
The bracket is positive, since $x>\sin x\cos x$. Also $\sin x-x\cos x=\int_0^x u\sin u\,du\ge0.33x^3$, so integration gives $0<A-D<3.4U/[(1+U^2)n^2]$. For $n\le z\le n+1$ put $l=n/z\ge32/33$, $y=\pi/z$. Differentiating $Q_n$ gives
$$
 -Q_n''(z)=\frac{y^2}{z}
 \frac{2C(C^2-1)\sin y\cos y}{(1+(C^2-1)\sin^2 y)^2}
 \ge\frac{2U^3l^4\cos x}{(1+U^2)^2 n}
 >\frac{1.7U^3}{(1+U^2)^2 n}.
$$
Here $\sin y\ge l\sin x$. The certificate checks $MU^2>4(1+U^2)$, so the loss of at least half the last bound from the tangent at $n$ exceeds $A-D$. This proves (12) and hence strict (3) for these cells when $k>n$. The large-order estimates follow the argument of [submission 13885, Section 5](https://github.com/DTitovAI/physics-commons-research/blob/b4f4b7ca13b803ac802c54a589671ccc64551bbf/pc-15166/proof.md).

## 6. Finite tests and conclusion

The [certificate](certificate.md) checks all order ranges in Section 1. In addition to the constraints in Section 5 it requires the missing-cell test in (3). At every degree $j\ge4$ it uses $h_i=c_i-P_i(1)$ and the strict tests for every class
$$
 4h_i+2D>2B,\qquad h_i+2D>B.
$$
They imply $j h_i>(j-2)B-2D(j-3)$ by affine extrapolation from $j=4$. Summing over the $j$ corners after dividing this inequality by $j$ proves strict (4), by (5).

At degree three, a triple with the original labels and no marks has (4) directly at $\mu=1$ since $c_i-P_i(1)=\beta_i$. Here both grouped orders have the same label and zero $\beta$, including their $k>n$ weight choice. For **every other** multiset of three classes, including repetitions, the certificate finds a common $\mu>0$ such that
$$
 (\mu-1)H+\sum_i(c_i-P_i(\mu))+\mathcal L+\alpha e_v-B>0.
 \tag{13}
$$
Here $\mathcal L=0$ or a certified lower bound from (8) under its weight hypothesis. By (2) and the definition of $J_i$ this proves strict (4).

Equality in Section 3 now leaves only the original unmarked label triples. Grouped cells with $k>n$ were excluded by strict (3). Every remaining corner therefore attains (5) and (6) at the standard weight and $\mu=1$. Thus $y=d_n$, $\psi=\pi/n$ and $L=C$. By (2) each cell has $n$ sides. Its vertices are on its circumcircle, also a centered Euclidean circle in its site chart. The Euclidean turns are constant, so the cell is a regular centered polygon. For example, consecutive central angular gaps add in pairs to $4\pi/n$, and the transverse midpoint condition in (5) makes those two gaps equal by reflection about the radius. The hyperbolic and Euclidean rotations about this center agree.

At the endpoint of an unchanged adjacent pair the remaining angle determines the third order uniquely, since $d_n$ decreases strictly with $n$ at fixed $U$. The side and sector determine the regular polygon. Continue along each newly determined edge in the connected diagram from the common exterior. This restores every original face and its disk, proving the theorem.

