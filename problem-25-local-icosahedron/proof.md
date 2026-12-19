# A strict local Tammes optimum for 72 points and optimal rotational icosahedral packings at 72, 110 and 150

Denis Titov · Independent researcher

For a set of unit vectors let $c(X)=\max_{i<j}x_i\cdot x_j$. Smaller values are better.

**Result I.** There exists a 72-point code $X_*$ with
$$
0.90684928544443990031682507924992799646620434852870581
< c(X_*) <
0.90684928544443990031682507924992799646620434852870583 .
$$
After least-squares rotational alignment, any labeled unit code differing from it by at most $1/20000$ in maximum absolute coordinate has strictly larger $c$ unless equal. This allows arbitrary perturbations, including those that break every symmetry. The submitted decimals are a close representative. The strict local statement concerns the nearby exact root.

**Result II.** Among distinct-point codes invariant under all 60 proper rotations of a regular icosahedron, the following are the exact optima specified by equations below. The intervals have width $10^{-16}$.

| size | lower endpoint | upper endpoint |
|---:|---:|---:|
|72|0.9074861693320367|0.9074861693320368|
|110|0.9390721909246768|0.9390721909246769|
|150|0.9556560930836164|0.9556560930836165|

The other seven requested sizes are impossible with these symmetries. All three lower endpoints are strictly larger than the corresponding task reference cosines (0.906849285445, 0.939026290863, 0.955020893900). The restricted class therefore cannot match the supplied records even with the stated $10^{-10}$ tolerance. No global optimum is claimed without the symmetry restriction.

## I. A neighborhood in the full space of configurations

### I.1. A finite root certificate

The 37 decimals in center.json are 12 triples followed by a scalar $c_0$. Expand each triple to six ordered points by its three cyclic shifts and the three cyclic shifts of $(-y,-x,-z)$. These signed permutations form a group of rotations. At this center select every unordered pair with dot product above 0.90684. The resulting 147 edges are exactly the union of 25 orbits under simultaneous action on both endpoints. All nonedges have dot product below $c_0-10^{-4}$. The script local.py checks these finite statements and the orbit permutations.

Use a vector variable $q$ of size 37. The quadratic map $F(q)$ has 12 components $x_i\cdot x_i-1$ for the representatives and 25 components $x_i\cdot x_j-c$ for one edge from each orbit, using the above expansion. Write $q_0$ for the center and put $\rho=10^{-54}$. The following are tests on rational numbers. The infinity matrix norm is maximum absolute row sum.

Take $T$ to be an approximate inverse of $F'(q_0)$ rounded to multiples of $10^{-10}$. It is used only if
$$
 \|I-TF'(q_0)\|_\infty+6\rho\|T\|_\infty<1/2,\qquad
 \|TF(q_0)\|_\infty<\rho/2.
$$
The Jacobian variation bound $6\rho$ follows by differentiating three products of signed coordinates, including repetitions. Thus $q\mapsto q-TF(q)$ maps the closed cube of radius $\rho$ into itself and is a contraction there. Its fixed point is a root since $T$ is invertible by the first inequality. It is the only such root in the cube. Orbit symmetry enforces all 147 equalities. The nonedges stay strictly below $c$ since the change of any dot product is at most $6\rho+3\rho^2$ and the change of $c$ at most $\rho$.

For reproducibility, local.py uses $S=10^{66}$ on the variables, $S^2$ on function values and $B=10^{10}$ on inverse entries. Central differences at offsets one integer unit give exact Jacobian columns scaled by $S$, as the map is quadratic. Final comparisons are made using unbounded integer arithmetic.

### I.2. Allowing all 216 coordinate changes

Let $x_i$ now be the exact points. Given other unit points, rotate them by a least-squares minimizing proper rotation and write $y_i=x_i+\Delta_i$. A minimizer exists by compactness. Differentiation in each rotation direction gives $\sum_i x_i\times\Delta_i=0$. Define $h=\max_{i,k}|\Delta_{ik}|$. Suppose $c(Y)\le c(X_*)$. The following rows can be applied to the displacement vector.

| linear row | upper bound |
|---|---:|
| $x_i\cdot\Delta_j+x_j\cdot\Delta_i$ for a contact | $3h^2$ |
| $x_i\cdot\Delta_i$ | $0$ |
| $-x_i\cdot\Delta_i$ | $3h^2/2$ |
| each component of $\sum_i x_i\times\Delta_i$ | exactly zero |

Indeed the first row is at most $-\Delta_i\cdot\Delta_j$ and $x_i\cdot\Delta_i=-\|\Delta_i\|_2^2/2$. The rows are built at the rational center. For each signed coordinate $e$ of a representative, the program seeks integer row weights $w$ scaled by $B$, nonnegative except on the three equality rows. It verifies the signs. Call the rows $A_l$, with integer costs $k_l$ of 6, 0, 3 and 0 in the displayed order. Check
$$
 C=\max_e\sum_l w_l k_l,\qquad
 E=\max_e\left(\left\|\sum_l w_l S A_l(q_0)-BS e\right\|_1
       + S\rho\sum_l |w_l|\,m_l\right).
$$
Here $m_l$ counts the listed coefficients, including zeros, so the second term covers the uncertainty in every row. The code uses row lengths 6, 3, 3 and 144 respectively. Rotating and relabeling the whole configuration by its six symmetries permutes contacts and radial rows, and signed-permutes the equality rows. All signed coordinates are covered because both signs and all three coordinates were checked for each representative. The displaced configuration need not have these symmetries.

On a coordinate attaining the maximum,
$$
 h\le \frac{E}{BS}h+\frac{C}{2B}h^2.
$$
The integer test $2\cdot20000(BS-E)>CS$ excludes $0<h\le1/20000$. In the recorded run $C/(2B)$ was about 17458.56 and $E/(BS)$ less than $10^{-7}$. Different numerical proposals are harmless when the integer tests pass. This also gives a neighborhood in ordinary Euclidean distance modulo rotations. For instance Frobenius distance at most $1/20000$ after some rotation suffices, because the minimizing rotation has no larger Frobenius error.

## II. The symmetry obstruction

### II.1. Orbit structure and folding

Write $g=(1+\sqrt5)/2$. Use the unit-normalized cyclic permutations of $(0,\pm1,\pm g)$ as the icosahedron. A flag of incident vertex, edge and triangular face gives a spherical triangle with unit corners
$$
 V=(0,a,b),\quad E=(0,0,1),\quad F=(d,0,f),
\quad a=1/\sqrt{2+g},\ b=ga,\ d=1/(g\sqrt3),\ f=g/\sqrt3 .
$$
Here $E$ is the edge midpoint direction and $F$ the face center direction. The three walls are $x=0$, $y=0$, and $D\cdot X=0$ with inward unit normal $D=(-g/2,-1/2,1/(2g))$. Write $S X=X-2(D\cdot X)D$.

For clarity, the 20 projected faces each split into six such flag triangles. The wall reflections preserve the vertex set by substitution and exchange adjacent flags. The adjacency graph is connected, and a flag fixes its three linearly independent unit corners. Hence the full group has order 120 with exactly 60 rotations. Vertex, edge and face directions have orbit sizes 12, 30, 20. Their nonidentity rotations account for $6\cdot4+15+10\cdot2=59$ rotations on the axes through opposite corners. Every other point has orbit size 60, including points inside an open wall. Each exceptional orbit can occur only once. Thus admissible counts have the form $60k+12i+30j+20l$ with $i,j,l$ zero or one. Testing the ten sizes leaves just
$$
 72=12+60,\qquad 110=20+30+60,\qquad 150=30+60+60.
$$

A point can be folded into the closed flag triangle by successive reflections in violated walls. Each reflection weakly increases its dot product with every point of the triangle, and strictly increases it with any fixed interior point. The orbit is finite. The folded representative is unique, since the flags tile the sphere and on shared faces the wall reflection fixes the point. In particular, from a point of the triangle the nearest direction of each corner type is the corresponding corner. Both signs of each axis occur. For two generic representatives $X,Z$ in the triangle, the largest cross-orbit dot product for equal parity is $X\cdot Z$. For opposite parity it is the maximum over the three single wall reflections of $Z$. Indeed for interior representatives the last step of a nonempty folding path ends at $Z$ from a single reflected copy. The wall case follows by continuity. Parity here refers to whether the chosen folds use the same or opposite orientation, since rotations have index two.

### II.2. The three caps

Put $p=(\sqrt5-1)/4=\cos(2\pi/5)$. Among self-orbit pairs the largest dot is the maximum of
$$
 p+(1-p)(V\cdot X)^2,\quad 2(E\cdot X)^2-1,\quad (3(F\cdot X)^2-1)/2 .
$$
These are the smallest nonzero rotations about the respective axes, by the axial rotation formula. Including an exceptional orbit adds the dot with the corresponding corner as a constraint. At the values considered all these dots are positive, and for a present corner its linear constraint implies the self-orbit bound about that axis. Indeed $p+(1-p)c^2\le c$ for $c\ge p/(1-p)$ up to 1, and the other two inequalities follow for $0\le c\le1$. All necessary cap inequalities are
$$
 V\cdot X\le v,\qquad E\cdot X\le e,\qquad F\cdot X\le q
$$
where

| size | $v$ | $e$ | $q$ |
|---:|---:|---:|---:|
|72|$c$|$\sqrt{(1+c)/2}$|$\sqrt{(1+2c)/3}$|
|110|$\sqrt{(c-p)/(1-p)}$|$c$|$c$|
|150|$\sqrt{(c-p)/(1-p)}$|$c$|$\sqrt{(1+2c)/3}$|

The fixed orbits themselves fit. For example the largest distinct internal dots for vertices, edge directions and face directions are $1/\sqrt5,g/2,\sqrt5/3$ respectively. The largest edge-to-face dot is $f$. These follow by taking normalized vertex sums for adjacent pairs or triangular faces. The short exact test in corners.py checks them separately.

### II.3. One generic orbit

Set $u=(q-fe)/d$, $y=(v-be)/a$ and $T=(u,y,e)$. For 72 and 110 let $c_*$ be a root of $\|T\|^2=1$ in the respective interval at the start. The sign changes and strict interior conditions are checked by ico.py. This point satisfies all three caps with equality. For any hypothetical competitor meeting the same threshold, write its folded unit representative as $X=\lambda V+\mu E+\nu F$ with nonnegative coefficients. Then
$$
 1=X\cdot X\le \lambda v+\mu e+\nu q=X\cdot T\le1.
$$
This forces $X=T$. Strict improvement is impossible. The same reasoning at either root rules out two different roots in the interval since both would be optimal threshold values.

### II.4. Two generic orbits

Use the 150 row and the same $u,y$. Define
$$
 P=(\sqrt{1-c^2-y^2},y,c),\qquad Q=(u,\sqrt{1-c^2-u^2},c).
$$
Take a root of $P\cdot S Q=c$ in the stated 150 interval. The script establishes opposite signs at the two endpoints and positivity of all needed radicands throughout. It verifies the chamber conditions, unused caps, and slack for the two other mirrors. Thus the edge directions together with the rotation orbits of $P$ and $S Q$ attain the threshold. They are distinct, since the maximum cross dot is less than one.

It remains to exclude a better pair of arbitrary representatives $X,Z$ at that threshold. Here is the finite interval argument in ico.py. Each representative has horizontal coordinates in $[0,0.36]\times[0,0.53]$ by $D\cdot X\ge0$, and third coordinate $\sqrt{1-x^2-y^2}$. The restrictions follow by setting the other horizontal coordinate to zero in $gx+y\le z/g$ and bounding by $d$ or $a$. Reject a box only when a cap or the chamber inequality fails throughout. For equal parity, a squared distance smaller than $2(1-c)$ excludes a box pair. For opposite parity the necessary test uses the minimum of the three reflected squared distances. Each is
$$
 \|X-Z\|^2+4(N\cdot X)(N\cdot Z)
$$
for its inward wall normal $N$. The upper bound on the product uses nonnegativity on the feasible portion of the box.

**Chords at equality.** For the remaining opposite-parity boxes, try the following test in either order. Expand
$$
 S Z=\alpha V+\beta E+\lambda(X+P),\qquad
 S P=\gamma F+\delta E+\mu(Z+Q).
$$
If all four coefficients $\alpha,\beta,\gamma,\delta$ are negative, then
$$
 X\cdot S Z-P\cdot S Q=(X-P)\cdot S Z+(Z-Q)\cdot S P\ge0.
$$
Indeed the chord is perpendicular to the sum of its endpoints and the other terms use the active upper caps at $P,Q$. The signs can be checked without division. With $m=X+P$, $w=SZ$, the denominator is $a m_x>0$, with numerators $w_y m_x-w_x m_y$ and $a(w_z m_x-w_x m_z)-b(w_y m_x-w_x m_y)$. For the other expansion interchange $x,y$ and replace $a,b$ by $d,f$, using $m=Z+Q,w=SP$.

If every test is inconclusive, bisect a longest horizontal interval. All operations use enclosing integer multiples of $10^{-26}$, with integer square roots and outward division. The program asserts a depth limit and fails if a box remains undecided. The terminal counts are

| relative parity | outside | separation fails | chord comparison | max depth |
|---|---:|---:|---:|---:|
|equal|17102|1501|0|38|
|opposite|1318|281|254|20|

This proves the lower bound for every representative pair and hence the exact optimum. It also identifies the root in its bracket uniquely by optimality. No symmetry of the two generic orbits relative to each other was imposed in the exclusion.

## Scope of the computation

The official checker sees only the rounded free 72-point witness. It does not verify either of the two theorems. For these, run local.py, corners.py and ico.py with assertions enabled. The first uses numerical linear algebra to propose rational witnesses. The others use only integer or exact rational arithmetic. A separate expert check of the arguments and implementations is welcome.
