# Controlling the discrete error without discarding the boundary energy

[Statement and notation](proof.md). The estimate below uses the same lattice as the one in the defect calculation, only rotated to match the central star. Its orientation is free when that star is bad.

## 3. A uniform estimate over shifted observers

Choose a nonnegative smooth radial nonincreasing cutoff $\chi$ equal to one on the unit ball and zero outside radius two. Split $W$ as $W\chi$ and
$$
 f_R(x)=W(x)\big[\chi(x/R)-\chi(2x/R)\big],\qquad R=2,4,8,\ldots
$$
by telescoping. Write $f$ for one piece, with $R=1$ for the first one, and $A=A_R$ from (2), including $A_1=\|W\|_{C^3(B_2)}$. Thus $f$ is supported in $B_{2R}$ and $\|D^k f\|_\infty\le C A R^{-k}$ for $0\le k\le3$. The $B_r$ with numerical or variable subscripts in this section denote radius-$r$ balls.

At $i$ use relative coordinates $y_j=x_j-x_i$ and $\Lambda_i=U_i\Lambda$, where $U_i$ aligns one nearest-neighbor lattice ray with one ray of the actual star when it is good. Put
$$
 b_i=\sum_{|y_j|\le 40R} d_j,\quad
 \delta_i(u)=a\sum_j f(y_j-u)-\int_{\Omega-x_i} f(y-u)\,dy,\quad
 q_i(u)=a\sum_{z\in\Lambda_i} f(z-u)-\int_{\mathbb R^2}f .
$$
We prove, uniformly for $|u|\le1$,
$$
 |q_i(u)|\le C A,\qquad
 |\delta_i(u)-q_i(u)|\le C A b_i . \tag{9}
$$
The shift is needed for the second variable of the pair energy.

Write $g(y)=f(y-u)$, $S_j=C_j-x_j$. A cell contributes
$$
 a g(y_j)-\int_{S_j}g(y_j+v)\,dv .
$$
Only cells with $|y_j|\le2R+2$ may contribute. There are $O(R^2)$ such cells by separation. Using (6) and Taylor's formula through first order, the absolute contribution is at most $C A(d_j+R^{-2})$. On the ideal lattice only the second term is present. Thus $|q_i|\le C A$ and $|\delta_i|\le C A(1+b_i)$. This proves (9) when $b_i\ge\delta$, for the fixed small constant in Section 2.

**Intermediate defects.** Suppose $\gamma/R\le b_i<\delta$, where $\gamma>0$ is a small fixed number chosen below. The ball of radius $2R+3$ is covered by $\Omega-x_i$ by (7) and its boundary argument. Every relevant cell has second moment $\mu I+O(d_j)$. Taylor expansion to second order gives
$$
 \delta_i(u)=-\tfrac{\mu}{2}\sum_j\Delta g(y_j)+O\big(A b_i+A/R\big).
$$
Indeed the cubic remainders cost $O(A/R^3)$ per relevant cell. Apply the zeroth order formula once to $\Delta g$:
$$
 \left|a\sum_j\Delta g(y_j)-\int_{\Omega-x_i}\Delta g\right|
 \le C A\big(R^{-2} b_i+R^{-1}\big).
$$
Here the variation on a cell is $O(A R^{-3})$ and the area error costs $O(A R^{-2} d_j)$. The integral is zero by coverage and compact support. The same argument gives $|q_i|\le C A/R$ on the lattice. Since $1/R\le b_i/\gamma$, this proves (9). An independent bound on the absolute quadratic remainders without the Laplacian cancellation would have lost one power of $R$.

**Small defects.** Suppose $b_i<\gamma/R$ with $\gamma<\delta$. We detail the local matching adapted from [#3140](https://github.com/OpenRSI-Foundation/physics-commons/issues/3140). For each $z\in\Lambda_i$ within radius $2R+4$ choose a simple nearest-neighbor path to $z$ starting from zero of length at most $2|z|\le12R$. Indeed write $z$ as a nonnegative integer combination of the consecutive unit rays enclosing it. The sum of the coefficients is at most $2|z|/\sqrt3$. Realize the first step using the central alignment and every following turn by counting rays in order from the reversed incoming edge. All visited stars are within $40R$ and full. Up to the first repeated actual vertex each departing vertex occurs only once. The angular error of every step is then at most $C b_i$ by summing the local angular errors, and the displacement error of every prefix is at most $C R b_i$. Choose $\gamma$ so this is below $1/10$. The first repeat is impossible, since the two distinct ideal prefix endpoints have distance at least one.

The realized endpoints $y_{j(z)}$ for distinct $z$ are likewise distinct. They include all sites within $2R+2$, since a nearest lattice point lies within $1/\sqrt3$, and its realized endpoint is then strictly less than one from the given site. Thus all nonzero contributions on either side are matched, with zeros allowed on one side. The incoming edge also aligns the endpoint star up to $C b_i$, modulo the hexagonal symmetries. By (6) and bounded edge length of the hexagon,
$$
 |y_{j(z)}-z|\le C R b_i,\qquad
 |S_{j(z)}\triangle H_i|\le C b_i . \tag{10}
$$
In the area and first moment terms keep the sharper bounds $C d_{j(z)}$ from (6), since the reference area and zero first moment are independent of orientation.

For $|v|\le1$ set $Q(y,v)=g(y+v)-g(y)-\nabla g(y)\cdot v$. We have $|Q|\le C A R^{-2}$ and $|\nabla_y Q|\le C A R^{-3}$. The difference of the integrals of $Q$ in a matched pair of cells is bounded by
$$
 C A R^{-2} b_i + C A R^{-3} R b_i .
$$
The first term pays for the symmetric difference in (10), the second for the shifted centers on the common part. The area and linear terms cost a further $C A d_{j(z)}$. Summing over $O(R^2)$ matched sites gives (9), including when $b_i=0$. All constants are independent of the chosen shift and of $N$.

## 4. Averaging the other variable

Even on a perfect lattice $q_i(0)$ need not vanish. It is independent of $i$ by radial symmetry. In contrast,
$$
 \int_{H_i}q_i(u)\,du=0
$$
exactly, because $z-H_i$ tiles the plane as $z$ runs over $\Lambda_i$. Using (6) and (9),
$$
 \left|\int_{S_i}\delta_i(u)\,du\right|\le C A (d_i+b_i).
$$
There is an exact identity
$$
 a^2\sum_{i,j} f(x_i-x_j)-\iint_{\Omega\times\Omega} f(x-y)\,dx\,dy
 =a\sum_i\delta_i(0)+\sum_i\int_{S_i}\delta_i(u)\,du .
 \tag{11}
$$
The two mixed sum-integrals cancel by evenness and the cell partition. As $\sum_i b_i\le C R^2 D$ by packing, subtracting $aN q_i(0)$ for any one index from (11) leaves an error bounded by $C A R^2 D$.

Sum over scales using (2). All individual full-space integrals and lattice sums converge absolutely by the same condition. The outcome is
$$
 a^2\sum_{i,j} W(x_i-x_j)=
 \iint_{\Omega\times\Omega} W(x-y)\,dx\,dy+
 aN\left(a\sum_{z\in\Lambda}W(z)-\int_{\mathbb R^2} W\right)+O_W(D).
$$
The term $a^2NW(0)$ cancels exactly. Also $\iint_{\Omega\times\Omega}W=|\Omega|\int W-P_W(\Omega)$. Apply (7) and divide by $a^2$ to obtain (8). This proves the comparison for any separated set without assuming that a minimizer is part of any lattice.

[Energy and shape](shape.md) · [Internal review](review.md)
