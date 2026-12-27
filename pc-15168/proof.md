# Solid packings and solid coverings with four faces at a vertex

## 1. Two negative answers

**Theorem.** For every integer $p\ge 10\,000$, in the regular tiling $\{p,4\}$ of the hyperbolic plane of curvature $-1$, both of the following arrangements are solid.

* The packing by all face incircles (disks of inradius $r$).
* The covering by all closed face circumdisks (radius $R$).

In either arrangement, if finitely many disks are placed anew, preserving their radii and the relevant packing or covering property, the multiset of centers is unchanged. No condition is imposed on how far they move. Only the final configuration matters.

This supplies counterexamples to both universal assertions about more-than-trihedral uniform tilings in [PC-15168](https://openrsi.foundation/openrsi-physics/commons/p/PC-015168/). It leaves the classification of other tilings and the least possible $p$ outside the claim.

The proof counts incidences using a vertical direction. For a packing, both sets of centers are separated. For a covering, only the old centers are separated. We handle the other direction of the count by bounding the **union** of the possible directions from each old center.

## 2. Geometry

The standard regular tiling $\{p,4\}$ exists since $1/p+1/4<1/2$. For instance, the hyperbolic reflection triangle with angles $\pi/p,\pi/4,\pi/2$ subdivides it into flags. The faces are regular right-angled $p$-gons, the tiling is edge to edge and the symmetry group is vertex-transitive. The triangle consists of a face center, a vertex and an adjacent side midpoint. The angle cosine rule at the right angle gives $\cosh R=\cot(\pi/p)$. Neighboring face centers are $2r$ apart by reflection in the common side. At an endpoint of that side, the two rays to the centers meet at a right angle. Thus
$$
 C=\cosh R=\cot(\pi/p),\qquad
 \cosh(2r)=C^2,\qquad L=e^R .
 \tag{1}
$$
All distinct old centers are at least $2r$ apart because the inballs have disjoint interiors. Every point of a face is within $R$ of its center by convexity of hyperbolic disks. Also $r<R<2r$.

We use
$$
 p/4<C<L,\qquad C+1<p/2,\qquad L>2500,\qquad
 e^r\ge C>L/2 .
 \tag{2}
$$
Indeed, with $a=\pi/p$, $\cos a>9/10$, $\sin a\le a$ and $\tan a>a$, so $p/4<C<p/\pi$. The last bound on $e^r$ follows from $e^{2r}\ge\cosh(2r)$.

Use the upper half-plane, with height the imaginary coordinate. A horizontal translation followed by a positive dilation puts any chosen point $x$ at $(0,1)$ while preserving all height comparisons. For a point $z=(u,t)$ at distance $d$ from $(0,1)$,
$$
 2t\cosh d=u^2+t^2+1.
$$
If $d>0$ and $\phi$ is the angle at $(0,1)$ between the upward vertical and the geodesic to $z$, then
$$
 1/t=\cosh d-\sinh d\cos\phi.
$$
This follows, for example, by applying the cosine rule with the third point $(0,e^b)$, dividing by $\cosh b$ and letting $b$ grow to infinity, using the distance formula on the left. In particular, when $t\ge1$,
$$
 \phi\le\theta(d),\qquad
 \theta(d)=\arccos(\tanh(d/2))=2\arctan(e^{-d/2})\le 2e^{-d/2}.
 \tag{3}
$$

**Counting lemma.** At most 18 members of a $2r$-separated set can be at height at least that of $x$ and at distance at most $2R$ from $x$.

Put $x=(0,1)$. For each such point $z_i=(u_i,t_i)$,
$$
 1\le t_i,\qquad u_i^2+t_i^2+1\le (L^2+L^{-2})t_i .
$$
For $i\ne j$, separation implies
$$
 L^2/4 \le C^2\le
 \cosh d(z_i,z_j)=
 \frac{(u_i-u_j)^2+t_i^2+t_j^2}{2t_it_j}
 \le (L^2+L^{-2})(1/t_i+1/t_j).
$$
There can be at most one point with $t_i\ge16$ since two would give an upper bound at most $(L^2+L^{-2})/8<L^2/4$. All remaining points satisfy $|u_i|\le4L$ since $t_iL^{-2}<1$. For two of them,
$$
 (u_i-u_j)^2\ge 2t_it_j C^2-t_i^2-t_j^2
 \ge L^2/2-512\ge L^2/4 .
$$
The interval $[-4L,4L]$ holds at most 17 coordinates separated by $L/2$. This proves the lemma.

## 3. Packing

In a putative finite rearrangement cancel the common centers, including all fixed disks. Write $Y$ for the missing old centers and $X$ for the new ones. Both sets have the same finite size $m$. Assume $m>0$. Count pairs $(x,y)\in X\times Y$ with $d(x,y)<2r$. Assign the pair to the lower endpoint, breaking ties in favor of $x$. The counting lemma applies at each endpoint because each opposite set is $2r$-separated. There are at most $36m$ pairs.

Now fix $x\in X$ and choose any original face containing it. Its center $c$ has $0<s=d(c,x)\le R$ since $x$ is off the old set. The $p$ neighboring centers $z$ are all at distance $2r$ from $c$, in equally spaced directions. For $\alpha=\angle xcz$, the distance cosine rule gives
$$
 d(x,z)<2r
 \quad\Longleftrightarrow\quad
 \cos\alpha>\coth(2r)\tanh(s/2).
$$
The right-hand threshold is at most
$$
 \coth(2r)\tanh(R/2)=
 \frac{C^2}{(C+1)\sqrt{C^2+1}}<
 \frac{C}{C+1}<1-\frac{2}{p}.
$$
Consequently every $z$ with $\alpha\le 2/\sqrt p$ is at distance strictly less than $2r$ from $x$, by $\cos\alpha\ge 1-\alpha^2/2$. Each must be missing, hence belongs to $Y$. The arc of directions has length $4/\sqrt p$ and contains at least $2\sqrt p/\pi-1>36$ of the $p$ equally spaced directions. The resulting count exceeds $36m$, a contradiction.


## 4. Covering

Again cancel the common centers, this time with multiplicities. Let $Y$ be the missing old centers and let $X$ be the multiset of new centers. Both have size $m$. No point of $Y$ occurs in $X$. We allow new disks to coincide with each other or with a retained disk. Assume $m>0$.

**Vertex requirements.** For every $y\in Y$ and every vertex $v$ of its old face, some $x\in X$ must satisfy $d(x,v)\le R$. This gives $pm$ requirements, one per ordered pair $(y,v)$ even at shared vertices.

To see this, the four old centers incident to $v$ lie at distance $R$ in directions separated by $\pi/2$. No other old center $z$ is within $R$ of $v$. Indeed, its direction would be within $\pi/4$ of an incident center $c$ and the cosine rule would give
$$
 \cosh d(z,c)
 \le C\cosh d(z,v)-(\sinh R)\sinh d(z,v)/\sqrt2
 < C^2 ,
$$
contrary to separation. The case $z=v$ also gives a strict inequality. Local finiteness follows from separation, so the nonincident old disks leave an entire neighborhood of $v$ free. On the segment from $v$ toward $y$, points a sufficiently small positive distance $h$ along it also miss the other three incident disks. For the two perpendicular directions the distance has hyperbolic cosine $C\cosh h>C$, and the opposite center is at distance $R+h$. These points must be covered by the finitely many new disks. Their union is closed, so it contains $v$. This argument is needed even though the vertex itself may still belong to old disks.

**Angular count.** If $x$ can meet a requirement $(y,v)$, then $0<d=d(x,y)\le 2R$. Writing $\psi=\angle xyv$, the cosine rule gives
$$
 C\ge C\cosh d-\sinh R\sinh d\cos\psi,\qquad
 \cos\psi\ge\coth R\,\tanh(d/2).
$$
Thus $\psi\le\theta(d)<\pi/2$. For $d\ge r$ we have the stronger bound
$$
 \theta(d)\le 2e^{-r/2}< 6/\sqrt p
 \tag{4}
$$
by (2). An arc of angular length $b$ contains at most $1+pb/(2\pi)$ of the $p$ vertex directions at $y$.

We upper bound the number of distinct requirements met by the entire multiset $X$ in three groups. Overcounting across groups is harmless.

1. **$d<r$.** For each $x$ at most one $y$ is this close, by separation of $Y$. The angular length is at most $\pi$, giving at most $m(1+p/2)$ requirements.
2. **$r\le d\le 2R$ and $y$ at least as high as $x$.** For each $x$ the counting lemma permits at most 18 such $y$. By (4) each gives at most $1+6\sqrt p/\pi$ vertex directions. This contributes at most $18m(1+6\sqrt p/\pi)$.
3. **$r\le d\le 2R$ and $x$ higher than $y$.** Now fix $y$. All such $x$ lie within angle $6/\sqrt p$ of the upward vertical at $y$ by (3)–(4). Every vertex they cover lies within another $6/\sqrt p$ in angle. The entire union therefore spans an arc of length at most $24/\sqrt p$, giving at most $m(1+12\sqrt p/\pi)$ requirements over all $y$. This estimate is independent of the number of new centers in each cone.

Combining these bounds and dividing by $m$ yields
$$
 p\le p/2+20+(120/\pi)\sqrt p
 < p/2+20+40\sqrt p <p
$$
for $p\ge10\,000$. The contradiction proves the covering assertion and finishes the theorem.

## 5. Scope and references

The question asks separately whether each arrangement always admits a finite change up to isometry. The theorem proves literal equality of the configurations after any allowed finite change in this family. This includes rearrangements with no continuous path between the two placements. No density optimality or stability after deleting disks is asserted. In particular the case of five squares per vertex is a different tiling.

* [Physics Commons, PC-15168](https://openrsi.foundation/openrsi-physics/commons/p/PC-015168/), the two questions and hypotheses.
* L. Fejes Tóth, [Solid Circle-Packings and Circle-Coverings, Studia Scientiarum Mathematicarum Hungarica 3 (1968), 401–409, p. 402](https://real-j.mtak.hu/5454/7/StudScientMath_04.pdf#page=32). The two conjectures immediately following the ones for trihedral tilings are the ones treated here.
* G. Fejes Tóth, L. Fejes Tóth and W. Kuperberg, [Ball packings in hyperbolic space, §3](https://arxiv.org/pdf/2202.10797#page=4), for the distinction between solidity, uniform stability and strong solidity.

