# Linear sampling suffices for prestress stability of second-order rigid flat rings

Denis Titov · Independent researcher · 20 December 2026 UTC

## 1. Result and comparison

We answer the [sampling question PC-90468](https://github.com/OpenRSI-Foundation/physics-commons/issues/3687) of Xinglang Zhang and Zhiqing Cui in the affirmative. We use their quadratic tests as stated. Let $e=(\cos\theta,\sin\theta)$ and let $J$ rotate by $\pi/2$. Let $t$ be any real trigonometric polynomial of degree at most $d\ge1$ with
$$
1/16\le t\le 1/2,\qquad |t'|\le 3/4,\qquad P=e/t+Je .
$$
Assume the set of $c$ with $\det(P-c,P')\ge0$ everywhere lies in the closed disk of radius 2. Write $h=2\pi/n$, $P_i=P(ih)$, $a_i=(P_i,1)$, with cyclic indices from 0 to $n-1$. Put
$$
K=\{v\in\mathbb R^n:\sum_i v_i a_i=0\},\qquad
Q(v)=\sum_{i<j}v_i v_j\, a_i\times a_j .
$$

**Theorem.** There is an absolute $C$ such that when $n\ge Cd$, either some $(c,1)\cdot Q$ is negative definite on $K$, or there is a nonzero $v\in K$ with $Q(v)=0$. In particular second-order rigidity implies prestress stability, using the negative of the first alternative's vector as preload.

Zhang and Cui's [research note, §§8–15](https://github.com/DelicateNorman/flat-hinge-sampling/blob/0a3c7e1f22f237c2f2d55253b5bf684bf1539afe/proof.md) proves a quadratic sampling bound. We use their projected area form, cancelling pair and seven-site correction. The new step is to **prescribe a continuous choice of positive area on the exact boundary of the sampled viewing set**. In each interpolation only two boundary witnesses are needed. Their mixture has large negative area when projected from the origin. This gives a topological zero of the two horizontal components before any short corrections are made. Consequently the corrections need only generate the vertical direction. We avoid comparing an eigenvalue of order $h$ with a sampling error of order $d^2h^2$.

The statement concerns the specified family. It leaves aside the unrestricted single-hole conjecture of [He and Guest](https://arxiv.org/abs/2005.01422v2) and the optimal constant.

## 2. The exact viewing set

All constants below are absolute. We require $dh$ sufficiently small, so $h$ is also small. By the bounds on $t,t'$ and Bernstein's trigonometric inequality applied to $t'$,
$$
 \sqrt5\le |P|\le\sqrt{257},\quad
 2\le |P'|\le C_0,\quad |P''|\le C_0d,\quad
 \det(P,P')=1+(1+t')/t^2\ge2 .
$$
Indeed the $Je$ component of $P'$ is $1/t$. Thus $h\le |P_{i+1}-P_i|\le C_0h$ for small $dh$. Define
$$
 F_i(c)=h^{-1}\det(P_i-c,P_{i+1}-c),\qquad
 D=\{ |c|\le 3:\ F_i(c)\ge0\ \text{for all }i\}.
$$
For $|c|\le3$ and $\theta$ in the edge interval $i$, $F_i(c)=\det(P(\theta)-c,P'(\theta))+O(dh)$ by integrating $P'$ and comparing initial points. Thus $F_i(0)\ge1$ and $D$ contains a fixed disk about zero. On $D$ the continuous determinants are at least $-C_1dh$. By affinity $c/(1+C_1dh/2)$ belongs to the continuous viewing set. Therefore $D\subset\{|c|\le2.1\}$ for small $dh$. Its boundary is polygonal with at least one tight edge at each point.

Write $b_i=P_i-c$, $r_i=|b_i|$. For $c\in D$ we have $\sqrt5-2.1\le r_i\le20$. Consecutive rays have principal angle increments in $[0,C_2h]$. Their sum is $2\pi$ by continuous deformation to zero, where the polar angle is $\theta+\arctan t$. In the interior all increments are strictly positive since each $F_i$ has nonzero gradient.

## 3. A convex choice of projected area

For $v\in K$ define
$$
 q_c(v)=(c,1)\cdot Q(v),\qquad \ell_c(v)=\sum_i r_i v_i.
$$
The first quantity is twice the signed area of the closed polygon with consecutive edges $v_i b_i$. A cyclic shift of the cut preserves it by closure. We claim that
$$
 \mathcal P_c=\{v\in K:q_c(v)>0,\ \ell_c(v)>0\}
$$
is convex even for $c\in\partial D$.

Merge equal consecutive rays cyclically by adding signed lengths. This preserves both forms. For each distinct ray of angle $\beta$ take its right normal of angle $\beta-\pi/2$. Between successive normals let $H(\phi)$ be the intervening polygon vertex dotted with $e(\phi)$. It is continuous, solves $H''+H=0$ on the intervals, and the derivative jump at each normal is the signed length. Consequently
$$
 \int H=\ell_c(v),\qquad \int(H^2-H'^2)=q_c(v).
$$
Indeed the latter is the sum of the support numbers times the signed lengths, equal to twice the signed area by the cross product formula. No simplicity of the polygon is required. On $\ker\ell_c$ the area is nonpositive by the circle Wirtinger inequality. At an interior center equality implies $H$ is a first harmonic, so all jumps vanish and $v=0$. For convexity divide two vectors by their respective positive $\ell_c$ and interpolate on $\ell_c=1$. The form is concave there since their difference belongs to $\ker\ell_c$. Returning to arbitrary positive scale proves the claim. In particular any positive-area vector can be oriented by a sign to belong to $\mathcal P_c$.

Suppose henceforth that no $q_c$ for $c\in D$ is negative definite. If some interior $q_c$ has top eigenvalue zero on $K$ in a fixed Euclidean metric, its kernel has dimension one by strict negativity on $\ker\ell_c$. The largest eigenvalue is simple and achieves a local minimum there. Differentiating its Rayleigh quotient at a maximizing unit vector $v$ gives $Q(v)_{xy}=0$ since the terms from the derivative of $v$ vanish. Hence $Q(v)=0$ and we are done. Otherwise $\mathcal P_c$ is nonempty throughout the interior.

## 4. Boundary data and the two-witness estimate

Fix any boundary point $p$ and a sampled edge $i$ tight there. In this paragraph lengths and projections refer to $p$. The two rays are exactly parallel and codirected. With $\delta_i$ the coordinate atom, take
$$
 w=\delta_{i+1}+A(\delta_i-\delta_{i+1}),\qquad
 A=\frac{r_{i+1}}{r_{i+1}-r_i}.
$$
Then $\sum w_j=1$, $\sum w_j b_j=0$, and $c_3/h\le |A|\le C_3/h$ since the absolute denominator equals the chord length. The sign of $A$ is the same at any two boundary points using this edge. Indeed the entire segment between them is tight, the radii vary continuously there and their difference never vanishes.

Pick three other rays with angular offsets $\pi/3,\pi,5\pi/3$ from the tight ray up to $O(h)$. This is possible by the maximum gap bound. The origin lies inside their triangle, whose barycentric vector $u$ for zero has all three weights bounded below uniformly by compactness of the radius and angle ranges. Extend $u$ by zeros. Then $v_p=u-w\in K$ and
$$
 \ell_p(v_p)=\sum u_j r_j>0,\qquad q_p(v_p)>0 .
$$
The pair contributes zero, the mixed part vanishes by closure of each group (cut just before the pair), and the three projected edges give a positively oriented triangle. Each fixed $v_p$ continues to belong to $\mathcal P_c$ for $c$ near $p$ relative to $D$.

**Key estimate.** For any two such witnesses $v_p,v_s$, including the same one twice, and $0\le\tau\le1$,
$$
 q_0(\tau v_p+(1-\tau)v_s)\ \le\ -c_4/h+C_4<0 .
$$
This is uniform even if the selected edges share an endpoint. To prove it, write the mixture as $z+\sum_{i\in E}A'_i D_i$ where $D_i=\delta_i-\delta_{i+1}$, $\|z\|_1\le2$, and there are at most two distinct edges in $E$. The coefficients are the weighted negatives of the $A$'s. Combine equal edges first. The sign observation gives
$$
 c_3/h\le \sum|A'_i|\le C_3/h,\qquad
 \sum (A'_i)^2\ge c_3^2/(2h^2).
$$
Place the cyclic cut outside the chosen edges, so each pair is consecutive in the linear order. Expand the ordered quadratic sum with this cut, using it also on the individual pieces even though they need not be closed. Each diagonal term on $D_i$ is $-h F_i(0)\le-h$. The coefficient of the product of two distinct differences ordered by the cut is
$$
 \det(P_i-P_{i+1},P_j-P_{j+1})=O(h^2).
$$
This includes $j=i+1$ because the shared point has determinant zero with itself. The mixed coefficient with an atom is $O(h)$. Outside the edge subtract consecutive positions, and at an endpoint the only nonzero determinant is that of the two endpoints. Finally the pure $z$ term is bounded. This proves the estimate.

## 5. A vertical positive value

Cover $\partial D$ by the relative neighborhoods of the witnesses. Subdivide the boundary circle into finitely many small closed arcs so that the two arcs meeting at each vertex lie in one member of the cover (use a Lebesgue number). Assign the corresponding witness to that vertex and linearly interpolate on each arc. At each point both assigned witnesses belong to the same $\mathcal P_c$. Convexity and §4 give a continuous boundary choice $V(c)$ with
$$
 q_c(V(c))>0,\qquad c\cdot Q(V(c))_{xy}=q_c(V(c))-q_0(V(c))>0 .
$$

Extend the section into $D$ while retaining only membership in $\mathcal P_c$. More explicitly, extend the boundary values constantly along radial segments in a thin collar. This works by compactness and the two strict inequalities defining membership. Cover the remaining interior with local constant choices, possible by §3 and continuity. A partition of unity with the interior sets disjoint from the boundary combines the sections and preserves their boundary values by convexity.

Put $G(c)=Q(V(c))_{xy}$. A fixed point of $c\mapsto\operatorname{proj}_D(c-G(c))$ exists by Brouwer. At such a point the nearest-point inequality with comparison point zero gives $c\cdot G(c)\le0$, excluding the boundary. At an interior fixed point $G(c)=0$. Thus we have $v=V(c)\in K$ with
$$
 Q(v)=(0,0,\lambda),\qquad \lambda=q_c(v)>0.
$$

## 6. Exact correction and uniformity

Use disjoint consecutive blocks of seven sites and discard at most six leftover sites. In each block take nonzero $w_B$ supported there, with $w_B\in K$ and $Q(v,w_B)=0$ for the symmetric polarization. There are at most six homogeneous linear conditions. Distinct blocks have zero mixed term by their separate closure. Write $w_B=\sum_i S_i D_i$ on the six internal edges, possible since its entries sum to zero, and normalize $\sum S_i^2=1$. Put $g_B=-Q(w_B)/h$. The vector version of the expansion in §4 gives
$$
 g_B=\sum_i S_i^2 (a_i\times a_{i+1})/h + O(h)
     =(P(\theta_B),1)\times(P'(\theta_B),0)+O(dh)
$$
at any site $\theta_B$ in the block. The mixed products of distinct chords before division are $O(h^2)$ with a bounded number of terms. In particular $g_{B,z}>0$ and $g_{B,xy}=JP'(\theta_B)+O(dh)$.

For every unit horizontal $u$, the periodic function $u\cdot JP$ takes values $-1,1$ at $e=u,-u$, respectively. Hence its derivative is at least $2/\pi$ somewhere on the intervening semicircle. A block site within $O(h)$ of that point exists, and the derivative changes there by $O(dh)$. Some $g_{B,xy}$ therefore has positive scalar product with $u$, uniformly for all directions. By separation, zero lies in the interior of the horizontal convex hull. A convex combination giving zero horizontally has strictly positive height. Rescaling it gives $Q(v)=\sum_B\gamma_B g_B$ with $\gamma_B\ge0$. Now
$$
 U=v+\sum_B\sqrt{\gamma_B/h}\,w_B\in K,\qquad Q(U)=0.
$$
Moreover $Q(v,U)=Q(v)\ne0$, so $U\ne0$.

Every uniform estimate used only absolute radius, speed and scaled second-derivative bounds, and smallness of $h$ and $dh$. The number of arcs in §5 and the width of the collar need no uniform bounds. Choosing $dh$ below one fixed positive threshold proves the assertion with an absolute linear sampling constant. No lower bound on a positive turning gap, no fixed profile limit and no condition on the number of simultaneous tight edges were imposed.
