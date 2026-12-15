# Ten enclosures for Coulomb energy and a limit of pair bounds at 972 points

Write $g(t)=(2-2t)^{-1/2}$ and $E(X)=\sum_{i<j}g(x_i\cdot x_j)$ for distinct unit vectors in three dimensions. Write $e_N=\min E$. Every energy below counts unordered pairs once.

**Results.** The following intervals contain $e_N$. Each right endpoint also bounds the energy of the corresponding [explicit configuration](submission/thomson.json) after radial normalization. All relative widths are less than 64 parts per million, measured against the lower endpoint. For $N=972$ we give a strict local minimum with exactly 24 orthogonal symmetries and a separate obstruction to proving its global optimality by any single positive-coefficient Legendre minorant. No new energy record or global identification of a minimizer is claimed.

| $N$ | lower | upper | degree | relative width below (ppm) |
|---:|---:|---:|---:|---:|
|532|134726.913048|134735.497303|96|64|
|743|264825.138949|264840.243766|128|58|
|752|271348.482535|271361.424907|128|48|
|812|316876.691639|316890.902571|132|45|
|912|400641.575395|400657.754984|144|41|
|972|455633.980954|455651.080936|128|38|
|1382|926550.209579|926576.536579|170|29|
|2000|1950535.871749|1950577.693023|200|22|
|2832|3926764.777034|3926841.982290|240|20|
|4352|9311174.158104|9311305.941767|285|15|

## 1. Global bounds

Use the classical spherical linear programming method, as in [Boyvalenkov et al.](https://arxiv.org/pdf/1503.07228). Let $f=\sum_{\ell\ge0}a_\ell P_\ell$ with $P_\ell(1)=1$, $a_\ell\ge0$ for $\ell>0$, $\sum|a_\ell|<\infty$ and $f\le g$ on $[-1,1)$. By the spherical harmonic addition theorem, $\sum_{ij}P_\ell(x_i\cdot x_j)\ge0$ for each degree. Since $|P_\ell|\le1$, summing and removing the diagonal gives

$$e_N\ge L_N(f)=\frac N2\left(Na_0-\sum a_\ell\right).$$

For each row take the integers $A_\ell$ of [minorants.json](minorants.json) divided by $D=10^{13}$. The auxiliary linear programs are only a search procedure. For the sign test put $t=1-2z^2$, $0\le z\le1$. The terminating Legendre expansion gives
$$P_\ell(1-2z^2)=\sum_{j=0}^\ell(-1)^j{\ell\choose j}{\ell+j\choose j}z^{2j}.$$
Thus $q(z)=D-2z\sum A_\ell P_\ell(1-2z^2)$ is integral. [lower.py](lower.py) recursively tests the coefficients of $(1+v)^d q(1/(1+v))$, $d=\deg q$. At a subdivision replace $q$ by $2^dq(z/2)$ and $2^dq((1+z)/2)$. Positive coefficients cover the whole corresponding closed interval, checking the constant of $q$ at zero as well. All branches finish at depth at most 14. The lower endpoint rounds $L_N(f)$ down. [upper.py](upper.py) normalizes each decimal vector in ball arithmetic, verifies noncollision, sums the individual pair energies and rounds up. The search code and the official checker are unnecessary for either inequality.

## 2. How far can this whole class of bounds go?

**Proposition.** For $N=972$, every minorant of Section 1, with no degree cap, satisfies
$$L_{972}(f)\le U <455635.618269.$$
Thus the best value in this class is bracketed within 1.638 energy units. Even that best value is more than 15.46 below the energy of the stationary orbit certified in Section 3.

A positive measure $\mu$ on $[-1,1]$ of mass $N-1$ with $1+\int P_\ell\,d\mu\ge0$ for every $\ell\ge1$ gives
$$L_N(f)\le \frac N2\int f\,d\mu\le \frac N2\int g\,d\mu=U.$$
The measure need not come from a point set. It specifies data that these moment inequalities alone cannot exclude. There is no claim here about bounds with additional geometric or higher-order constraints.

The two integer arrays in [measure.json](measure.json) encode chord radii $r_i/10^6$ from 0 to 2 and masses $m_i/10^{12}$. In the $t$ coordinate the density is constant on each bin between $x_{i+1}$ and $x_i$, where $x_i=1-r_i^2/(2\cdot10^{12})$. Hence
$$y_i=\frac{2m_i}{r_{i+1}^2-r_i^2},\qquad
U=\sum_i\frac{N m_i}{10^6(r_i+r_{i+1})}.$$
Both the mass and $U$ are checked exactly. For $\ell\ge1$, integrating the Legendre identity gives the moment as the sum over interior knots
$$\int P_\ell\,d\mu=\sum_i (y_{i-1}-y_i)
 \frac{P_{\ell-1}(x_i)-P_{\ell+1}(x_i)}{2\ell+1}.$$

**Finite part.** [barrier.py](barrier.py) uses rounded jumps at scale $C=10^{16}$ and the three-term Legendre recurrence at scale $S=10^{24}$ through degree $10001$. Each initial pair is exact. Each next value has additive residual less than $1/S$. To bound amplification, the homogeneous update $(a,b)\mapsto(b,c)$ has $c-xb=\ell(xb-a)/(\ell+1)$. It contracts the norm $\sqrt{a^2-2xab+b^2}$ since the initial square is $(a-xb)^2+(1-x^2)b^2$. Each residual adds at most $1/S$ in this norm. At interior knots $1-x_i^2\ge10^{-4}$, so each coordinate error at step $j$ is at most $100j/S$.

Let $V$ be the sum of absolute jumps and $B$ the number of bins. For $L=10000$ the absolute moment error is at most
$$B/C+(V+B/C)\,200(L+1)/S<10^{-10}.$$
Every computed slack exceeds $10^{-9}$.

**Infinite tail.** In Laplace's integral for $P_j(x)$ take $z=x+i\sqrt{1-x^2}\cos\theta$, averaging $z^j$ over $0\le\theta\le\pi$. This identity follows also by summing the geometric series and integrating to get $(1-2xt+t^2)^{-1/2}$. With $s=\sqrt{1-x^2}$ one has $|1-z^2|\le2s$ by squaring, and $|z|^2=1-s^2\sin^2\theta$. For $j>0$,
$$\frac1\pi\int_0^\pi |z|^j\,d\theta\le
 \frac2\pi\int_0^\infty e^{-2js^2\theta^2/\pi^2}\,d\theta
 =\frac{\sqrt{\pi/2}}{s\sqrt j}.$$
Here $\sin\theta\ge2\theta/\pi$ on the half interval. Therefore the absolute primitive in the knot sum at $\ell>L$ is at most
$$\frac{2\sqrt{\pi/2}}{(2\ell+1)\sqrt{\ell-1}}
 < \frac{4}{3(L+2)\sqrt L}.$$
For the last inequality use $\sqrt{\pi/2}<1.254$ and $L=10000$. The exact test $16V^2<9L(L+2)^2$ finishes the proof.

This is a bound on the strength of a specific method. The actual global optimum may lie above its upper cap. In particular the numerical agreement with a listed record gives no equality case for this linear program.

## 3. An isolated orbit with 972 points

**Theorem.** There is a strict local minimum modulo rotations whose energy is in
$$ (455651.08093508835944,\ 455651.08093508835946). $$
Its full orthogonal symmetry group has order 24. It is unique as a critical point on the slice below in the ball of radius $10^{-7}$, and its distance in slice coordinates from the supplied center is below $5\cdot10^{-11}$. Perturbations need not preserve any symmetry. These assertions concern a neighborhood of our own configuration.

### Coordinates and finite certificate

Write $p_i$ for the normalized decimal vectors. Their set is invariant under independent sign changes and cyclic coordinate permutations by an exact rational test before normalization. Point separation is checked after normalization. Let $B_i$ have two orthonormal tangent columns, built by crossing $p_i$ with a coordinate axis, normalizing and crossing again. Use coordinates
$$x_i(u)=(p_i+B_i u_i)/\sqrt{1+|u_i|^2},\qquad F(u)=E(x(u)).$$
For each tangent column $b$ at $i$ put the row $(p_i\times b)^T$ in $R$. These are the infinitesimal rotations. The symmetry gives $\sum p_i p_i^T=324I$ and hence $R^TR=648I$. Our slice $R^Tu=0$ has dimension 1941.

Let $d=p_i-p_j$, $r=|d|$, $K=3dd^T/r^5-I/r^3$. The pair contributes $-B_i^Td/r^3$ to the gradient at $i$ and $B_j^Td/r^3$ at $j$. Its mixed Hessian block is $-B_i^T K B_j$ and the diagonal block is $B_i^T K B_i+I/(2r)$, with the analogous expression at $j$. The curvature term follows from $p_i\cdot d=r^2/2$. For $H=D^2F(0)$, [local.py](local.py) verifies

$$
\min r>0.1,\quad \max_i\sum_{j\ne i}r_{ij}^{-4}<40000,\quad
\|\nabla F(0)\|_2<10^{-10},\quad H+RR^T\succ5I.
$$

The same script encloses $F(0)$ between 455651.0809350883594519 and 455651.0809350883594520. It uses 128-bit Arb balls. Each entry of $H+RR^T$ is enclosed within $10^{-8}$ of an explicit integer divided by $10^8$. A numerical Cholesky proposal after subtracting $5.02I$ is rounded to $Z/10^7$. Integer multiplication bounds the maximum absolute row sum of the residual, including $1944\cdot10^{-8}$ for entry errors, by $0.02$. This proves the inequality because $ZZ^T$ is positive semidefinite. Each row square sum is checked with unbounded integers before using signed 64-bit dot products. Cauchy-Schwarz bounds every partial dot product, and all remaining sums are range checked.

### From the center to an exact critical point

In the ball of radius $\rho=10^{-7}$ the chart has first, second and third derivative norms bounded by $1,3,20$. Indeed for $a=(1+|u_i|^2)^{-1/2}$ the bounds on the first three derivatives are $\rho,1+3\rho^2,9\rho+15\rho^3$ by differentiation. Use the product rule with $p_i+B_i u_i$ and the orthogonal projection formula for the derivative of normalization. Distances stay above $0.99r$. For $1/|d|$ the corresponding bounds are $1/|d|^2,2/|d|^3,24/|d|^4$, directly from the displayed $K$. For any three unit directions $v,w,z$ put $q_{ij}(v)=|v_i|+|v_j|$. The pair contribution to $|D^3F[v,w,z]|$ is at most
$$
\left(\frac{24}{.99^4}+\frac{18r}{.99^3}+\frac{20r^2}{.99^2}\right)
r^{-4} q_{ij}(v)q_{ij}(w)q_{ij}(z)
\le150r^{-4} q_{ij}(v)q_{ij}(w)q_{ij}(z).
$$
The $r$ here is the center distance, at most 2. By $(a+b)^3\le4(a^3+b^3)$, $\sum_{i<j}r^{-4}q_{ij}(v)^3\le160000$ and likewise for the other directions. Hölder gives $\|D^3F\|\le24000000$. Thus on the slice the Hessian is above $2I$ throughout the ball, since $5-2.4>2$.

On the slice boundary the outward radial derivative is at least $2\rho-10^{-10}>0$. The minimum on the closed ball is interior and unique by strict convexity. Its displacement is at most $\|\nabla F(0)\|/2$ by strong monotonicity. The energy drop is at most $\|\nabla F(0)\|^2/4$, giving the stated interval.

At any point in the ball the rotational velocity in these coordinates is, block by block,
$$B_i^T(\omega\times(p_i+B_iu_i))-u_i[p_i\cdot(\omega\times B_i u_i)].$$
This differs from $R\omega$ in total norm by at most $(1+\rho)\rho|\omega|$. Its projection on the normal space of the slice is therefore invertible as a map from the three rotation parameters. The orbit directions and slice directions span. Rotation invariance and the inverse function theorem now give stationarity and strict local minimality modulo rotations, also for symmetry-breaking displacements.

### The exact symmetry group

Each of the 24 indicated orthogonal maps combined with the appropriate index permutation fixes the center and acts by an orthogonal map in the chart, preserving the rotation subspace, slice and ball. Uniqueness fixes the minimizing point under every such action.

For the converse use zero-based index 200. The sum of reciprocal distances to other sites at the center differs from its value at 200 by less than 0.001 for exactly 12 indices, and by more than 0.03 for all others. Its unique nearest neighbor is 876 at distance below 0.1184, with all other distances above 0.1198. These are separate ball tests. Moving to the minimum changes each pair distance by less than $10^{-10}$, hence each site sum by less than $0.00002$, using separation above 0.099. An orthogonal symmetry has at most 12 choices for the image of 200. Once this is fixed its nearest neighbor is fixed too, and these two vectors are independent. At most two orthogonal maps realize any ordered pair of images. Thus 24 is also an upper bound.

## 4. Scope

The reference value at 972 is the number in the [task](https://openrsi.foundation/openrsi-physics/#task-thomson-large-n) attributed there to [Wales and Ulker (2006)](https://doi.org/10.1103/PhysRevB.74.212101). Equality to the tabulated precision does not identify the orbit with an earlier point list. Our local statement uses no such list. No claim of priority for a symmetry pattern is made. The contributions proposed for mathematical review are the explicit all-degree ceiling together with the lower certificate, the validated orbit and the ten finite enclosures. A better configuration elsewhere or a stronger global bound using joint constraints on triples is compatible with all of these results.

## 5. A geometric inequality separating the dual measure

Here is an explicit constraint to add beyond the moment tests. In any configuration of $n\ge5$ distinct points on the unit sphere let $Q$ count unordered pairs with chord distance below $a=0.119$, and $M$ those with distance in $[a,b]$, $b=0.125$. Then
$$M\le 3n-8+9Q.$$
The dual measure of Section 2 violates this inequality: it has $Q=0$ and $M=2908.359577304928$ in pair-count units, whereas $3(972)-8=2908$. Thus it cannot even be an average of realizable pair laws. This excludes a specific obstruction. It does not show that the new optimal lower bound must exceed the one in Section 1.

**Angular test.** For directions from a point $p$ to two neighbors at chord lengths $r,s\in[a,b]$, project to the tangent plane and let $\theta\in[0,\pi]$ be the smaller angle. If the neighbors are at mutual distance $h$, then
$$
\cos\theta=\frac{1+((r-s)^2-h^2)/(2rs)-rs/4}
{\sqrt{1-r^2/4}\sqrt{1-s^2/4}}.
$$
If $h\ge a$, the right side is at most $(1-(a^2-(b-a)^2)/(2b^2))/(1-b^2/4)<0.56$. Hence $\theta>2\pi/7$, using $\pi<22/7$ and $\cos t\ge1-t^2/2$. If $h\le b$, the cosine is at least $1-b^2/(2a^2)-b^2/4>0.4>\cos(2\pi/5)$, so $\theta<2\pi/5$.

**Separated sets.** First let $Q=0$. Every counted edge $xy$ is exposed on the Euclidean convex hull by the vector $x+y$. Indeed its endpoint value is at least $2-b^2/2$, while every third point has value at most $2-a^2$, strictly smaller. If the hull is planar this gives at most $n$ edges. Otherwise triangulate its faces, obtaining a sphere triangulation with $3n-6$ edges and all vertices of degree at least three. There is no assumption about the position of the origin inside this hull.

Suppose at most one triangulation edge is longer than $b$. Any vertex whose incident triangles all have short sides (length at most $b$) has degree at least six. To see this, its neighbor directions have pairwise angular separation above $2\pi/7$. Every edge in the link cycle has angle below $2\pi/5$. Its endpoints must be consecutive in circular order since an intervening ray on the shorter arc would require more than $4\pi/7$. The link therefore follows the circular order. No gap in that order can exceed a half turn: its complementary arc would contain a third direction, again contradicting the upper bound on the smaller angle. Thus all gaps are below $2\pi/5$ and more than five are needed.

Only the endpoints and two opposite vertices of the possible long edge can have degree below six. Euler's identity $\sum_v(6-d_v)=12$ would then require all four to have degree three. Adjacent degree-three vertices in a sphere triangulation force the four faces of a tetrahedron: each endpoint's link is the triangle formed by the other endpoint and the two opposite vertices. Those four faces exhaust the connected triangulation, impossible when $n\ge5$. At least two edges must be longer than $b$. This proves $M\le3n-8$.

**Removing the separation assumption.** Induct on $n$ starting at five, where $Q>0$ makes the inequality immediate. If $Q>0$, take a vertex of maximum degree $s\ge1$ in the graph of pairs shorter than $a$. Its annular neighbors can be greedily colored in that graph using at most $s+1$ colors. Each color has at most six points by the angular lower bound. Delete the vertex: $Q$ drops by $s$ and $M$ by at most $6(s+1)\le3+9s$. This proves the assertion by induction.

To compare with $\mu$, multiply its bin masses by $972/2$. Only two occupied bins meet the annulus and neither crosses an endpoint. The [rational check](geometry.py) verifies the angle constants and the strict violation. All individual configurations, and therefore their mixtures, obey the inequality with the same linear dependence on both counts.
