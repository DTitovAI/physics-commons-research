# Finite defects in the right-angled regular tilings

## 1. Results

Use curvature $-1$ and the regular edge-to-edge tiling $\{p,4\}$ with $p\ge5$. Let $O$ be its set of face centers. A packing has disjoint open disk interiors and a covering uses closed disks. A relocation preserves the number and radius of the disks moved and fixes all the others. There is no restriction on the paths or on the distance moved.

**Packing theorem.** For every $p\ge8$, the face incircles are solid. In fact, if a packing of the same radius differs from $O$ on a finite set and has at least one center outside $O$, then it has at least two more missing old centers than new off-site centers. Consequently, the packing stays solid up to congruence after any single disk is deleted.

**Covering theorem.** For every $p\ge48$, finite relocation of the face circumdisks preserving coverage leaves their center multiset unchanged.

These are strengthened counterexamples for [PC-15168](https://openrsi.foundation/openrsi-physics/commons/p/PC-015168/). The earlier [submission 10584](https://github.com/OpenRSI-Foundation/physics-commons/issues/10584) proved solidity for both arrangements for $p\ge10000$. Its [proof](https://github.com/DTitovAI/physics-commons-research/blob/4ad8b878e4290442ed22b4057f6ef7d32faf982d/pc-15168/proof.md) supplies the vertex requirement and the idea of counting an angular union in the covering problem. The packing argument here uses a planar graph. The covering argument uses two possible elevated centers and an angular budget shared by a near center and one elevated center. The bounds are sufficient. The least orders and a general classification are not claimed.

### Geometry

The reflection triangles of angles $a=\pi/p,\ \pi/4,\ \pi/2$ give the tiling with all face angles right. Write $r$ for the inradius and $R$ for the circumradius. The triangle angle cosine rule at the side midpoint, then the right triangle joining neighboring centers through an endpoint of their common side, give
$$
 C=\cosh R=\cot a,\qquad B=\cosh(2r)=C^2,\qquad r<R<2r .
$$
Indeed, the neighboring centers are reflections at distance $2r$, and their rays from the endpoint meet at right angles. Distinct old sites are $2r$-separated by disjointness of the inscribed interiors. A face lies in its closed circumdisk by convexity, so the original arrangements have the stated properties.

## 2. Four strict conflicts force a deficit

Call $y\in O$ a conflict of $x\notin O$ when $d(x,y)<2r$. We first show that every such $x$ has at least four conflicts for $p\ge8$. Choose a face containing it with center $o$. Then $s=d(o,x)\in(0,R]$, so $o$ counts. The $p$ side-neighbors of $o$ are at distance $2r$ in bearings spaced by $2a$. A neighbor at angle $\alpha$ to the ray $ox$ counts exactly when
$$
 \cos\alpha > \coth(2r)\tanh(s/2).
 \tag{1}
$$
This follows from the distance cosine rule. Here $C\ge1+\sqrt2$.

For all $s\le R$, the right side of (1) is bounded by
$$
 \frac{C^2}{(C+1)\sqrt{C^2+1}} <\frac C{C+1}
 \le \cos(2a)=\frac{C^2-1}{C^2+1}.
$$
The last comparison reduces to $C^2-2C-1\ge0$, with equality at $p=8$. The strict first bound suffices, so the two closest neighbor bearings always count.

For $s\le s_0=\log(11/5)$, even the third closest bearing counts. Its angle is at most $3a$ and
$$
 \coth(2r)\tanh(s/2)\le \frac{3}{8\sqrt{1-C^{-4}}}<\cos(3\pi/8)\le\cos(3a).
$$
For example, $C^2>29/5$ gives a squared upper bound $(9/64)/(1-25/841)<(2-1.415)/4$.

For $s\ge s_0$ choose the closest vertex bearing, at angle at most $a$. The face opposite across that vertex has center $z$ on the same bearing at distance $2R$ from $o$. Its center is distinct from every side-neighbor. The distance cosine rule gives
$$
 \frac{\cosh d(x,z)}{C^2}\le
 F(s)=(2-C^{-2})\cosh s-2\sqrt{\frac{C^2-1}{C^2+1}}\sinh s.
$$
The right side is positive and convex since it is a distance cosine at the fixed angle $a$, divided by $C^2$. At $s=s_0$ use $\sqrt{(C^2-1)/(C^2+1)}\ge1-C^{-2}$ and $(\cosh s_0,\sinh s_0)=(73,48)/55$ to get
$$
 F(s_0)\le10/11+23/(55C^2)<1 .
$$
At $R$, $F(R)<1$ is equivalent to $\cos a>1-1/(2(C+1))$. Indeed $1-\cos a=1/((C^2+1)(1+\cos a))$ and $C^2+1\ge2(C+1)$. Thus $z$ supplies the fourth conflict even for points on edges or vertices.

**Planar count.** Let $X$ be the finite set of new off-site centers and $Y$ the missing old sites. Every conflict of a member of $X$ lies in $Y$. Join all such pairs by geodesic segments. No edge contains another vertex as that vertex would be too close to an endpoint of its own class. Two disjoint-ended edges cannot cross, since the two within-class distances would sum to at most the sum of the edge lengths by the triangle inequality at the crossing. The former sum is at least $4r$ and the latter strictly less. This also excludes overlap of disjoint-ended edges. Edges from one vertex cannot overlap without containing another vertex.

Hence this is a simple planar bipartite graph. Each component with edges has at least five vertices because every vertex of $X$ has degree at least four. In each such component $e\le2v-4$ by Euler's formula (including the tree case). If $X$ is nonempty, summing and allowing isolated old sites gives
$$
 4|X|\le e\le2(|X|+|Y|)-4,\qquad |Y|-|X|\ge2 .
$$
A finite relocation has deficit zero. A single deletion followed by a finite relocation has deficit one. Both exclude off-site centers. In the second case any two locations of the one remaining vacancy are congruent by face transitivity. This proves the packing theorem.

## 3. A joint angular budget for coverings

Cancel identical old and new centers with multiplicity. The remaining $m$ new centers form a multiset $X$ and the $m$ missing centers form a set $Y$. No center of $X$ belongs to $Y$. Coincidence with retained centers is allowed. Assume $m>0$.

### Requirements

Each of the $pm$ ordered pairs $(y,v)$ of $y\in Y$ and a vertex of its face must have some $x\in X$ with $d(x,v)\le R$. To see this, there are four incident old sites at radius $R$ from $v$ in perpendicular directions. A further old site at distance $h\le R$ would be within angle $\pi/4$ of one of them. The hyperbolic cosine of its distance to that site would be at most $C\cosh h-\sinh R\sinh h/\sqrt2<C^2$ (also strict at $h=0$), impossible. Separation implies local finiteness. Thus a neighborhood misses all nonincident old disks. Infinitesimally along the segment from $v$ toward $y$, the two adjacent centers have distance cosines $C\cosh h>C$ for displacement $h>0$ and the opposite one is at distance $R+h$. These points require new disks. The finite union of new disks is closed, so includes $v$.

If $x$ meets this requirement, $d=d(x,y)\in(0,2R]$ and the angle $\psi=\angle xyv$ obeys
$$
 \cos\psi\ge\coth R\tanh(d/2),\qquad
 \psi\le\theta(d)=2\arctan e^{-d/2}.
 \tag{2}
$$
Use the cosine rule and $\cos\theta(d)=\tanh(d/2)$. An arc of half-width $w$ at $y$ contains at most $1+pw/\pi$ vertex directions. All counts below are upper bounds, so overlaps may be counted repeatedly.

### Two high sites

Use heights in one fixed upper half-plane model. Put $T=9/4$. For any $x$ consider the sites $y\in Y$ at distance at most $2R$ with height at least $T$ times that of $x$. After a translation and dilation let $x=(0,1)$ and write $y_i=(u_i,t_i)$, $D_i=\cosh d(x,y_i)$. Thus
$$
 u_i^2+t_i^2+1=2t_i D_i,\qquad D_i\le 2B-1,\qquad t_i\ge T.
$$
For distinct sites separation gives
$$
 B\le\frac{(u_i-u_j)^2+t_i^2+t_j^2}{2t_i t_j}
 <2D_i/t_j+2D_j/t_i .
 \tag{3}
$$
Use $(u_i-u_j)^2\le2u_i^2+2u_j^2$. For a pair on the same side, order $|u_i|\ge|u_j|$. Then $(u_i-u_j)^2\le u_i^2$, so
$$
 B\le \frac{2B-1}{t_j}+\frac{t_j}{2t_i}.
 \tag{4}
$$
Also $(u_i-u_j)^2\le u_i^2+u_j^2$ for a same-side pair, so $B<(2B)(1/t_i+1/t_j)$. This forces both heights below $18$ since $1/2-1/T=1/18$. In (4) the right hand side is then less than $8B/9+4<B$ for $B>36$. There are at most two such sites, one on each side, with a zero coordinate assigned to either side.

By (3) at most one of the two can have $D_i<B/2$, since $2B/T<B$. When $D_i\ge B/2$, (2) gives
$$
 \cos^2\psi \ge \frac B{B-1}\frac{B-2}{B+2} >
 \left(\frac{B-1}{B+1}\right)^2=\cos^2(2a).
$$
After clearing denominators the difference has numerator $B^3-7B+2>0$. Since both cosines are positive, $\psi<2a$. An open arc of width $4a$ contains at most two vertex directions.

### Counting from the new disk

For each $x$ count all pairs with $d<r$, then those with $r\le d\le2R$ at high sites as above. There is at most one near site by separation. There are at most two far high sites. Budget one far high site of smallest distance together with the near site, if present. The other far high site costs at most two directions by the previous paragraph.

If both budgeted sites occur, their distances $s,d$ satisfy $s<r$ and $d\ge2r-s$. The function $\theta$ decreases and is convex on $[0,\infty)$ since $\theta'(u)=-1/(2\cosh(u/2))$. Hence
$$
 \theta(s)+\theta(d)\le\theta(s)+\theta(2r-s)
 \le\theta(0)+\theta(2r)\le\pi/2+2e^{-r}.
$$
The same bound applies to a single site. For $p\ge48$, $e^r\ge4p/9$ as verified below. Thus $2p e^{-r}/\pi<3/2$. The total number per $x$ is at most
$$
 2+\frac p\pi(\pi/2+2e^{-r})+2 < p/2+11/2.
 \tag{5}
$$

### Counting from the missing disk

It remains to count $r\le d\le2R$ when $x$ has height greater than that of $y$ divided by $T$. Fix $y$ and normalize it to $(0,1)$. Let $\phi$ be the bearing of $x$ from the upward vertical, in absolute value. If the new height is $t$, the cosine rule with a third point $(0,e^z)$ as $z\to\infty$ gives
$$
 1/t=\cosh d-\sinh d\cos\phi < T,\qquad
 \tan^2(\phi/2)<\frac{T-e^{-d}}{e^d-T}\le \frac T{e^r-T}.
$$
Hence **all** these new disks together can meet only vertices in one arc about the upward vertical with half-width at most
$$
 2\sqrt{\frac T{e^r-T}}+2e^{-r/2}
 \le\frac{3/\sqrt{4/9-9/(4\cdot48)}+3}{\sqrt p}
 <\frac{5\pi}{2\sqrt p}.
 \tag{6}
$$
This gives at most $1+(5/2)\sqrt p$ requirements per $y$, without any separation of the new centers.

For the scalar estimates, $a\le\pi/48$, $\cos a\ge1-a^2/2$, $\sin a\le a$ and $3.14<\pi<22/7$ give $C>(317/1000)p$ and $B>36$. Then
$$
 e^r=(\sqrt{B+1}+\sqrt{B-1})/\sqrt2
 \ \ge\sqrt{2(B-1)}>4p/9,
$$
since $2((317/1000)^2-1/48^2)>16/81$. The constant on the left of the strict comparison in (6) is below $7.8$.

Combining (5) and (6) and dividing by $m$ forces
$$
 p < p/2+13/2+(5/2)\sqrt p < p .
$$
The last inequality holds at $48$ since $35^2>25\cdot48$, and the margin increases thereafter. This contradiction proves the covering theorem.

## 4. Context

* [L. Fejes Tóth, Solid Circle-Packings and Circle-Coverings, Studia Sci. Math. Hungar. 3 (1968), 401–409, p. 402](https://real-j.mtak.hu/5454/7/StudScientMath_04.pdf#page=32) states the higher-valence conjectures for packings and coverings. Each universal claim already fails by the family in submission 10584. The present improvement enlarges the proven ranges and adds the one-deletion conclusion.
* [G. Fejes Tóth, L. Fejes Tóth and W. Kuperberg, Ball packings in hyperbolic space, §3](https://arxiv.org/pdf/2202.10797#page=4) discusses the solidity notions. A vacancy can move, which is why congruence matters for the one-deletion statement.
* For comparison, [D. Goel, strong solidity for the three-valent tiling](https://hexagonmath.org/pdf/2611.01143v1) discusses a different tiling and off-lattice conflicts. No result on three-valent tilings is used in the proof here.
