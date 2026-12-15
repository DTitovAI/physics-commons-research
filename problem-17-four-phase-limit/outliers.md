# Sharp upper bound under convergence in distribution

Denis Titov · Independent researcher

This strengthens the [uniform theorem](proof.md). We retain its graphs, strict stability, nonsynchrony, density normalization and constant $D$.

**Theorem.** It is enough that, after rotations, the mean squared angular distance to the set of four corners tends to zero. The same sharp limsup bound $D$ and the same equality proportions hold. Equivalently one may consider any sequence with a weak phase limit supported by a rotated square. All phases of an exceptional set of $o(n)$ vertices can be arbitrary. Their squared deviations can carry almost all of the total variance a priori.

The additional idea is to eliminate these vertices in the two stability tests separately. Their net cost is strictly negative on the scale of their deviation, even if their local mean fields tend to zero. Simply deleting them would lose the degree and equilibrium estimates at second order.

## 1. Two scales

Let $h^2$ now denote the minimum mean squared angular distance to a rotated square. Use a minimizing rotation and let $s^0$ denote the signed offsets, with any tie rule. A subsequence with $h=0$ is impossible. With two or more occupied corners stability on group constants fails, and with one corner the state is synchronous. As in the uniform proof pass to limits with $d\ge D$.

Choose $\tau$ among powers of two between $h^{1/3}$ and $h^{1/4}$ such that the mass $\alpha$ of the exceptional set $J=\{|s^0|>\tau\}$ satisfies
$$
 \alpha\tau^2=o(h^2),\quad \alpha=o(h),\quad \alpha^2+\alpha h=o(h^2).
$$
Indeed the sum over the dyadic levels of the first product is at most $4h^2/3$ by summing for each vertex separately. The number of levels tends to infinity. The complement consists of the four bulk groups, used for all the quantities from the uniform proof unless stated otherwise.

At a bulk vertex the difference of the adjacent degrees is uniformly $o(1)$ because the exceptional mass is $o(1)$. The common adjacent limit $H$, the vanishing opposite mass and the proof that $H>0$ in Section 1 carry over. For the indicator tests give the exceptional vertices value zero, which adds $O(\alpha)$ to each cost. If only one limiting corner is occupied, **every** vertex, including each exceptional one, must align with the field of that corner to within $o(1)$. The open-semicircle contradiction still applies.

Rotate again by $\int_0 t_0 s^0/\int_0 t_0=O(h)$ and keep group assignments. Write $s$ for adjusted bulk offsets, and $\theta$ for angles from the adjusted axes. Then $\max_{\rm bulk}|s|\le 2\tau$ and $\int_{\rm bulk}s^2=O(h^2)$. Denote by
$$
 Z=\int_J \operatorname{dist}(\theta,\tfrac{\pi}{2}\mathbb Z)^2
$$
the exceptional second moment. By minimality of the original rotation,
$\int_{\rm bulk}s^2+Z\ge h^2$.

## 2. Error accounting on the bulk

Here are the replacements in Sections 1–3 of the uniform proof.

* Multiplication by the bulk offsets incurs an additional error at most $\alpha\int_{\rm bulk}|s|=o(h^2)$. Thus $\sum K_i\le S+o(h^2)$ as before. For the trace test the group compression with zero values on $J$ is positive semidefinite. Its diagonal gets $O(\alpha)$ additional contributions. Consequently the opposite mass $B$ and the individual $|K_i|$ are $O(h^2+\alpha)=o(h)$ and $\tau^2 B=o(h^2)$.
* In the degree-difference estimate the additional term is at most $\alpha$ at every vertex. The $L^2$ bound remains $O(h)$. Thus $\int_i t_i s=o(h)$ by the consecutive $K_i$ estimates and the rotation. This is sufficient wherever the weighted means are multiplied by a bulk mean, which is $O(h)$. In particular $|\mu_i|\le C\sqrt{R_i}+o(h)$, so $\sum X_i^2+Z\ge c h^2$ for some $c>0$ eventually.
* The minimum degree estimate loses at most $\alpha$ in normalized degree and the opposite-degree deficit costs $O(\tau^2 B)=o(h^2)$ in the second moments. Both (2) and (3) hold. In the cross terms $O(|\mu_i|\sum |K_j|)=o(h^2)$. Hence the entire bulk calculation still gives the upper bound on the stability cost used to derive (4), in units of the **total** $h^2$.

We show next that the remaining cost, from edges touching $J$, can be made at most $-c_1 Z+o(h^2)$ with $c_1>0$. We use one fixed test row from the simplex containing the limiting masses.

## 3. Two extra inequalities for that row

With limiting masses ordered $(w,a,b,c)$ as in Section 4, the greatest even mass is $b$ and the greatest odd mass is $a$. The same test row that proves the four-mass lemma satisfies
$$
 4(1-e)b(D-a-b)>a^2,\qquad 4ea(D-a-b)>b^2. \tag{5}
$$
Divide by $b$ or $a$ respectively. Since $a^2/b$ and $b^2/a$ are convex for positive masses, it suffices to verify the strict bounds at the simplex vertices. [certificate.py](certificate.py) checks these 3,520 inequalities, including at the sharp point.

Take a slightly smaller constant $D_0<D$ and slightly larger caps $a_0>a,b_0>b$ so that (5) persists with $D_0,a_0,b_0$, even with both right sides multiplied by $1+\gamma$ for some $\gamma>0$. We also have $D_0>2\max(a_0,b_0)$ by the tetrahedron vertices, and $2b_0+a_0,\ 2a_0+b_0\ge D_0$ by (2). Apply these fixed bounds for all sufficiently large graphs.

For an exceptional vertex let $q_i$ be its normalized degree to bulk group $i$. Their sum is at least $D_0$. Set
$$
 X=\max(q_0,q_2),\ A=\min(q_0,q_2),\qquad
 Y=\max(q_1,q_3),\ B'=\min(q_1,q_3),\qquad T=A+B'>0.
$$
Then $X\le b_0,\ Y\le a_0$. For $x=q_0-q_2,\ y=q_1-q_3$ we claim
$$
 4(1-e)XT\ge (1+\gamma)y^2,\qquad 4eYT\ge(1+\gamma)x^2.
$$
For the first use $T\ge D_0-a_0-X$. If $X\ge (D_0-a_0)/2$, the product $X(D_0-a_0-X)$ is smallest at $b_0$ on this interval, and $|y|\le a_0$. Otherwise $|y|=2Y-(Y+B')\le 2a_0+2X-D_0$. This bounds $X$ below by $(D_0-2a_0)/2$. On the remaining interval the difference
$$
 4(1-e)X(D_0-a_0-X)-(1+\gamma)(2a_0+2X-D_0)^2
$$
is concave and positive at both ends by the preceding case and the zero of the squared term. The second inequality follows by interchange. Multiply by $x^2 A/T$ and $y^2 B'/T$ respectively and add to obtain
$$
 4(1-e)x^2 q_0q_2+4e y^2 q_1q_3\ \ge\ (1+\gamma)x^2y^2. \tag{6}
$$


## 4. Eliminating the exceptional vertices

Represent the two group-constant tests by $(0,1,0,-1)$ with probability $e$ and $(-1,0,1,0)$ with probability $1-e$. These have exactly the forward increments in Section 3. Write $Q_x=q_0+q_2,\ Q_y=q_1+q_3,\ r=\sqrt{x^2+y^2}$. The complex neighbor field divided by $n$ differs from $x+iy$ by $O(h+\alpha)$ uniformly, by the bulk first absolute moment and the exceptional mass. Equilibrium and the strictly positive diagonal of the cosine Laplacian imply
$$
 x=r\cos\theta+O(h+\alpha),\qquad y=r\sin\theta+O(h+\alpha).
$$
This estimate involves no division by the possibly small field.

Fix $0<\rho<D_0-2\max(a_0,b_0)$, so $Q_x,Q_y>\rho$. Assign the exceptional vertex the test value $z=-Q_x\cos\theta/\max(r,\rho)$ for the even test and $z=Q_y\sin\theta/\max(r,\rho)$ for the odd one. These choices are uniformly bounded. The cost on its incident bulk edges, normalized by $1/n$ before averaging the vertices, differs by $O(h+\alpha)$ from the cost with the bulk phases and test vectors replaced by the corner angles and group constants. This uses bounded test coefficients and $\sum_i\int_i|\phi_i|=O(h)$. For the even test that cost is
$$
 (x\cos\theta+y\sin\theta)z^2 + 2Q_x\cos\theta\, z + x\cos\theta.
$$
For the odd test use the negative linear sign and replace the final term by $y\sin\theta$. The quadratic coefficient is unchanged.

If $r\le\rho$, the even cost is at most $(r-Q_x^2/\rho)\cos^2\theta+O(h+\alpha)$, and similarly for the odd cost with sine. The weighted sum is bounded above by a strictly negative constant for large $n$, since both $Q$'s exceed $\rho$ by a fixed margin.

If $r\ge\rho$, the weighted sum, up to $O(h+\alpha)$, is
$$
 \frac{(1-e)x^2(r^2-Q_x^2)+e y^2(r^2-Q_y^2)}{r^3}
 = \frac{x^2y^2-4(1-e)x^2q_0q_2-4e y^2q_1q_3}{r^3}
 \le -\gamma r\cos^2\theta\sin^2\theta+O(h+\alpha)
$$
by (6). The trigonometric factor is at least $4/\pi^2$ times the squared distance to the nearest corner. Integrating, and allowing $O(\alpha^2)$ for edges internal to $J$, proves the asserted bound $-c_1 Z+o(h^2)$.

## 5. Conclusion and rigidity

Pass to limits $x_i=\lim X_i/h$ and $\zeta=\lim Z/h^2$. We have $\sum x_i^2+\zeta>0$. Inequality (4) now has the additional term $c_1\zeta$ on the left. If all $x_i$ vanish this is impossible. Otherwise the certificate forces $d=D$, the equality masses and $\zeta=0$. The limiting wiring conclusion in the uniform proof also survives since $\alpha\to0$. In particular an exceptional set that dominates the squared phase deviations cannot realize the sharp limit.

The lower construction from [O'Keeffe](https://arxiv.org/pdf/2610.21271v1) still applies. Thus the optimum is sharp for this larger class. Phase distributions with a limit outside every rotated square and the finite graph-record problem remain outside this result.

