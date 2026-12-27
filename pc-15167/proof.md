# Solidity of every gap-filled regular hyperbolic disk packing

## 1. The assertion and the two tests

**Theorem.** Let $p,q\ge3$ be integers with $1/p+1/q<1/2$. In the curvature $-1$ regular tiling $\{p,q\}$, take every face incircle and fill every vertex gap with the disk centered at that vertex and tangent to the incident incircles. If finitely many disks are placed anew, keeping their radii and leaving interiors disjoint, the collection of disks is unchanged, including the radii at their centers.

This gives an affirmative answer to [PC-15167](https://openrsi.foundation/openrsi-physics/commons/p/PC-015167/). We compare only the initial and final packings. We make no assumption about paths, the diameter of the change, or its number of connected components.

The proof is computer-assisted. The integer interval certificate [check.py](check.py) completes a parameter split in Section 7. All geometric inequalities and the treatment of arbitrary finite changes are given below. No search over rearrangements is involved.

The initial cells have side counts $n=2p$ and $q$. When a single price for a change of side count works for both cells, a polygon area argument suffices. Otherwise we count two kinds of angles around vertices of a weighted Voronoi diagram. A perpendicular foot can lie outside its side segment. In that case the two ends give opposite signs. The key is to charge the nearer end to the farther one and bound precisely how much angle this costs at the farther end.

### Geometry of the starting cells

Write $O$ for a face center, $V$ for a vertex and $M$ for the intervening side midpoint. The right triangle has angles $A=\pi/p$ at $O$, $B=\pi/q$ at $V$. Write $r=OM$, $s=OV-r$. The internal bisector at $O$ meets $MV$ at $Z$. The foot $T$ from $Z$ on $OV$ satisfies $OT=r$ and $ZT=ZM=t$ by reflection. Thus $VT=s$. The two right triangles $OMZ,VTZ$ and their reflections give regular polygons about $O,V$, with inradii $r,s$, respectively, and common side length $2t$. Specifically, the line $ZT$ divides the original flag into the part at $V$ and the part at $O$. Reflections about $OV$ and $MV$ supply the other halves of the sides. Three polygons meet at each $Z$, two of order $n$ and one of order $q$. This constructs the packing and its circumscribed cells.

Set $u_*=\sinh t$. Standard right triangle identities give
$$
 \cosh r=\frac{\cos B}{\sin A},\qquad
 v=\tanh t=\sinh r\,\tan(A/2)
 =\frac{\sqrt{\cos^2 B-\sin^2 A}}{1+\cos A},
 \qquad u_*=\frac{v}{\sqrt{1-v^2}}. \tag{1}
$$
For either cell let $N$ be its number of sides, $\rho$ its inradius, $\theta=\pi/N$, and $c=\tanh\rho$. Then
$$
 \cosh^2\rho=\frac{1+u_*^2/\sin^2\theta}{1+u_*^2},
 \qquad c=\frac{u_*\cos\theta}{\sqrt{u_*^2+\sin^2\theta}}. \tag{2}
$$
In particular the larger order has the larger radius.

## 2. Geometry after a finite change

For a disk of center $P$ and radius $\rho_P$ assign the points minimizing
$$
 \frac{\cosh d(P,X)}{\cosh\rho_P}
$$
among all disks to its closed cell, with ties included. On the hyperboloid these are homogeneous linear comparisons, hence half-plane tests. For two centers the values are strictly ordered in opposite ways at the two centers. The bisector crosses their joining segment perpendicularly at a point $H$. Since the distance between centers is at least the sum of the radii, the two distances to $H$ are at least the respective radii. Indeed compare values at the two facing radius endpoints on that segment. Both inequalities become equalities together, exactly at tangency. Thus each cell contains its disk.

The original cells of Section 1 give precisely this diagram. Across every side the two disks are tangent at the common foot. Local comparisons also give the global minimum. Follow a generic segment from another center to the test point. At each side crossed, the newly entered center gives the smaller value at the final point, by the half-plane test. Take limits on exceptional segments.

All the diagrams used here are locally finite with bounded polygonal cells. Originally the minimum value is uniformly bounded by the regular cells. Outside a bounded neighborhood of a finite change the old minimizing centers remain, and the new centers cannot compete there. On any compact region a uniform bound follows by comparison with one fixed center, and only finitely many centers can contribute by separation and bounded radii. These facts also show that the two diagrams coincide outside a compact set with only finitely many affected cells.

All centers are strictly inside their own cells. No three functions tie along an arc of a side, since the corresponding three linear forms would be affinely collinear and one would never be a strict minimum. Every site tied at a vertex has a positive sector there, as is seen by taking the segment toward its center. We allow arbitrary vertex valence $d\ge3$.

Write $\Delta$ for the change in a sum in which identical outside terms have been cancelled. Total cell area has change zero. For face, edge and vertex counts we have
$$
 \Delta F=0,\qquad \Delta(V-E+F)=0,\qquad
 \Delta\!\sum_Z (d_Z-2)=0. \tag{3}
$$
Indeed the face counts by radius are unchanged and Euler's formula applies inside a large generic polygon in the unchanged region, with identical boundary terms. One can take it to contain all affected cells. In particular $\Delta E=\Delta V\le0$ because all old valences were three and $\Delta(2E-3V)\ge0$.

### Equality and propagation

Once every vertex has the original triple of radii and every adjacent pair is tangent, the initial packing is forced. Start with any unchanged edge far out. Its pair of centers and the side of their joining line on which a diagram endpoint lies determine the third center at that endpoint. Its radius is fixed by the triple and its two distances by tangency. The two possible locations are reflections. In the equality cases below the endpoint has all three feet on its inward rays at positive distance, so the three successive angles between the rays toward the centers are all less than $\pi$. Thus the endpoint is inside the triangle of centers, on the same side of the joining line as the third center. The next endpoint across an edge is on the opposite side, since the common foot is interior to the edge. This propagates across the connected diagram. The argument includes equal radii.

## 3. A polygon criterion

Put
$$
 F_\rho(z)=z\arcsin(\cosh\rho\sin(\pi/z)),\qquad
 z>2,\quad \cosh\rho\sin(\pi/z)<1.
$$
A convex $j$-gon containing the disk of radius $\rho$ has area at least $2F_\rho(j)-2\pi$, with equality only for the regular polygon centered there and tangent on each side. Here are details. Translate each supporting line along the perpendicular through the center until tangent. The resulting intersection is bounded, lies inside the old polygon and has all the distinct tangent lines active (each contact point satisfies every other inequality strictly). Consecutive contact normals have gaps $2x_i<\pi$, with $\sum x_i=\pi$. Otherwise a radial ray avoids all the open exterior half-planes. The corner angle is $2\arccos(\cosh\rho\sin x_i)$ by the right triangle formula. Thus the area is twice the sum of $h(x_i)=\arcsin(\cosh\rho\sin x_i)$ minus $2\pi$. Strict convexity gives the claim, including the domain restriction at the mean. Indeed
$$
 h''(x)=\frac{\cosh\rho\,(\cosh^2\rho-1)\sin x}
 {(1-\cosh^2\rho\sin^2x)^{3/2}}>0,\qquad
 F_\rho''(z)=\frac{(\pi/z)^2}{z}h''(\pi/z).
$$
Also $F_\rho$ is strictly decreasing by convexity and $h(0)=0$.

It suffices to have a common positive $D$ strictly between the drops
$$
 F_\rho(N)-F_\rho(N+1)< D < F_\rho(N-1)-F_\rho(N) \tag{4}
$$
for each original type. An infeasible $N-1$ means no upper restriction. Convexity on the integers gives $F_\rho(j)\ge F_\rho(N)-D(j-N)$, strictly for $j\ne N$. The change in the total number of sides is $2\Delta E\le0$. Summing the area bounds forces equality in each, by (3). All cells are regular with the original side counts and all sides tangent. No nontrivalent vertices remain. For unequal orders the two corner angles differ, since the sine of the half corner angle is $\cos(\pi/N)/\cosh t$. Their sum around a trivalent vertex forces the original multiplicities. Propagation applies.

For $q=3$ use this argument first for the face disks alone, even when gap disks have moved. Their initial diagram is the regular $\{p,3\}$, so the single-type price $-F_r'(p)>0$ works. Once those disks are restored, every gap center must have distance at least $r+s$ from every face center. In any closed face the distance to its center is at most $r+s$, with equality only at its vertices by strict convexity of a disk. The finite rearrangement must therefore restore exactly the vertex disks.


### A uniform range for (4)

For $N\ge32$ and $2/5\le u=u_*\le1/\sqrt3$, (4) holds with $D=u-\arctan u$. To see this, put $\theta=\pi/N$ and $w=\sqrt{u^2+\sin^2\theta}$. At the prescribed radius (2),
$$
 -F_\rho'(N)=\frac{\theta w}{\sin\theta}
 -\arctan\frac{w}{\cos\theta}.
$$
As a function of $\theta$ with $u$ fixed this starts at $D$ and has derivative
$$
 \frac{u^2}{w}\frac{\sin\theta-\theta\cos\theta}{\sin^2\theta}.
$$
For $0<\theta<1/10$, use $\sin\theta\ge0.99\theta$ and $\sin\theta-\theta\cos\theta\le\theta^3/3$. Hence
$$
 0<-F_\rho'(N)-D<1.7u/N^2.
$$
Now keep $\rho$ fixed. For $N\le z\le N+1$ put $l=N/z\ge32/33$, $x=l\theta$ and $C=\cosh\rho$. We have $C\sin x\ge lu/\sqrt{1+u^2}$ by concavity of sine, $C^2-1=u^2\cot^2\theta/(1+u^2)$ and $1-C^2\sin^2x\le 1.022/(1+u^2)$. Consequently
$$
 F_\rho''(z)\ge\frac{u^3}{N}
 \frac{l^4(\theta\cot\theta)^2}{1.022^{3/2}}
 >0.8\,u^3/N.
$$
Here $\theta\cot\theta\ge\cos\theta\ge0.995$. Integrating with weight $N+1-z$ gives a correction exceeding $0.4u^3/N>1.7u/N^2$ to the linear approximation at $N$. This proves the forward inequality, and the backward one follows already from the strict derivative comparison.

If both $n,q\ge32$, (1) gives $u_*>2/5$ (use $\sin A<1/5$, $\sin B<1/10$). In general $v\le\cos A/(1+\cos A)\le1/2$ in (1), so $u_*\le1/\sqrt3$.

## 4. Signed angles and an edge comparison

We give a second sufficient test for the two-radius case. Write $0<a<b<1$ for the two values of $\tanh\rho$. A type is named by this value. Let $k\in\{1,2\}$ count the $b$ sites at each original vertex. Choose positive weights $W_a=x$, $W_b=y$ as specified in Section 5 and assign multiplier $\lambda_c=W_c\cosh\rho$ to a site of type $c$.

At a vertex $Z$ of the new diagram let $\sqrt{1+u^2}$ be the common minimizing value. On an incident edge with foot $H$ write $h=d(Z,H)$ and $d_P=d(P,H)$. Say the edge is positive here if the ray from $Z$ along the edge points toward $H$, negative if it points away. If $Z=H$, take both angular contributions below to be zero. The sign is common to both incident cells.

For a cell center $P$ take $\xi=\angle HPZ$ and $\delta=\pi/2-\angle PZH$ as unsigned magnitudes. Give both the sign of the edge when summing. The right triangle gives
$$
 \tan\delta=\frac{\sinh h}{\tanh d_P},\qquad
 \tan\xi=\frac{\tanh h}{\sinh d_P}
 =\frac{\tan\delta}{\cosh d(P,Z)},\qquad
 \cosh d(P,Z)=\cosh\rho\sqrt{1+u^2}. \tag{5}
$$
The sum of signed $\xi$ around each cell is $2\pi$. On each side, the two endpoint angles at $P$ add or subtract to give exactly its visual angle. At a vertex of valence $d$, the sum of signed $\delta$ is $(d-2)\pi$, since the angle from a center ray to either adjacent edge ray is $\pi/2$ minus its signed $\delta$, and the sectors sum to $2\pi$. At most one incident edge can be negative, as that edge takes more than $\pi$ between the adjacent center rays.

Give each half edge at $Z$ (one incident cell) the signed score
$$
 \sigma(\lambda_c\xi-\delta),\qquad \sigma\in\{-1,0,1\}.
$$
Here $\sigma$ is the edge sign at this endpoint. By (3) the total change of score is zero. We will normalize the score sum at every old vertex to zero, prove a nonpositive bound after payments at each new vertex, and identify all cases of equality.

Define, for $0<c<1$,
$$
 D_c(u)=\arctan(u/c),\quad
 X_c(u)=\frac{\arcsin(\sqrt{1-c^2}\sin D_c(u))}{\sqrt{1-c^2}},
 \quad H_c(u)=W_c\,X_c(u)/D_c(u),\quad
 f(u)=(1+u^2)^{-1/2}.
$$
By $d_P\ge\rho$ and (5), $\delta\le D_c(u)$, with equality for a tangent side. At tangency $\xi=X_c(u)/\cosh\rho$. At fixed $u$ the map $\delta\mapsto\arctan(\tan\delta/\cosh d(P,Z))$ is strictly convex on $[0,\pi/2)$, as follows by differentiating. Its chord from zero to $D_c(u)$ gives the bound on a positive contribution
$$
 \lambda_c\xi-\delta\ \le\ (H_c(u)-1)\delta. \tag{6}
$$
For $\delta>0$ equality requires tangency. Also $dX_c/dD_c=f(u)$, so $H_c$ is strictly decreasing, being $W_c$ times a running average of a decreasing function. The ratio $H_c(u)/f(u)$ is increasing. Indeed, with $D=D_c(u)$ its quotient by $W_c$ is
$$
 \int_0^1\frac{\sqrt{1+c^2\tan^2 D}}{\sqrt{1+c^2\tan^2(vD)}}\,dv.
$$
The logarithmic derivative of the numerator in $D$ is $c^2\tan D(1+\tan^2 D)/(1+c^2\tan^2 D)$, positive and increasing. The denominator has at most that logarithmic derivative.

**Payment on a side.** If a side has a negative end, attach both of its ends' scores to its positive end, for each incident cell. Call the ends $-$ and $+$. On each half $h_+>h_-$, $u_+>u_-$ and $\delta_+>\delta_-$. While moving along the line with fixed $d_P$, (5) gives
$$
 \frac{d\xi}{d\delta}=\frac{1}{\cosh d_P\cosh h},
 \qquad
 \frac{d(\lambda_c\xi)}{d\delta}=W_c f(u). \tag{7}
$$
Thus the combined score on that half is at most
$$
 (W_cf(u_-)-1)(\delta_+-\delta_-).
 \tag{8}
$$
This treats the outside-foot case without applying (6) with a reversed sign. Only finitely many sides can require payment.

### When can a payment occur?

In local angle estimates write $A=D_a(u)$ and $B=D_b(u)$, so $B<A<\pi/2$. Define
$$
 m=a\sqrt{\frac{a+3b}{3a+b}},\qquad z=\sqrt{ab}.
$$
At $u=a,m,z$, respectively, $4A=\pi$, $3A+B=\pi$, $A+B=\pi/2$ (use tangent addition and monotonicity).

At a negative end of an edge of types $i,j$, let $L$ denote the sum of its two unsigned $\delta$ values. The remaining halves must sum to $(d-2)\pi+L$. Their capacities are at most $2(d-2)A+D_i+D_j$. Thus
$$
 L\le 2A+D_i+D_j-\pi.
$$
In particular a negative end on $aa,ab,bb$ needs $u>a,m,z$, respectively. These same upper bounds on $L$ apply using the **farther** end's $u$, by monotonicity. They bound the amounts one must deduct from the available angles at the receiving vertex. This deduction concerns the smaller angle at the negative end, not the angle of the entire positive half.


## 5. Weight conditions

For a trivalent vertex with $i$ sites of type $b$ let $u_i$ solve $(3-i)D_a(u_i)+iD_b(u_i)=\pi/2$. Equivalently
$$
 (u_0,u_1,u_2,u_3)=
 \left(\frac a{\sqrt3},\,a\sqrt{\frac b{2a+b}},\,
 b\sqrt{\frac a{a+2b}},\,\frac b{\sqrt3}\right).
$$
These are obtained by taking the cosine of the angle sum. The $u_i$ increase with $i$. The signed sum condition implies $u\ge u_i$ at such a vertex. At each original vertex $u_*=u_k$, since every half is tangent and positive. Define the linear forms
$$
 T_i(x,y)=(3-i)x X_a(u_i)+i y X_b(u_i).
$$
Use the midpoint of the two points given by intersecting $T_k=\pi/2$ with $T_{k-1}=\pi/2$ and with $T_{k+1}=\pi/2$, respectively. The following tests are sufficient. The certificate verifies them only where this second method is used.

1. Both intersections exist. $T_k=\pi/2$ holds by construction, and $T_i<\pi/2$ for $i\ne k$. Thus the original vertex score $2T_k-\pi$ is zero.
2. The following comparisons hold:
$$
 u_1<a<m<z,\qquad u_2<m,\qquad 0<x<y<\sqrt{1+a^2},
$$
$$
 H_a(u_1)<1,\quad H_b(z)<1,\quad H_a(m)+H_b(m)<2,
 \qquad xf(a)<H_a(z). \tag{9}
$$
In particular all paired positive halves have strictly negative combined score by (8). For $u\le z$, a paired $a$ half at the receiving end has combined score at most $(H_a(u)-1)(\delta_+-\delta_-)$ by (8) and (9).
3. Put
$$
 E_i(u,C)=(\pi-2iB-C)(H_a(u)-1)+2iB(H_b(u)-1),
 \qquad A=D_a(u),\ B=D_b(u).
$$
For $i=1,2$ use the following intervals and loss bounds.

| $i$ | Initial interval, $C=0$ | Second interval | $C$ on second interval |
|---|---|---|---|
| 1 | $[u_1,a]$ | $[a,m]$ | $4A-\pi$ |
| 2 | $[u_2,m]$ | $[m,z]$ | $2(3A+B-\pi)$ |

On the initial interval either verify $H_a(u_i)>y f(u_i)$ or, only when $i\ne k$, check the strict test below directly. On the second interval always use the strict test.

**Strict test.** Wherever $H_b(u)\ge1$ require $\pi-2iB-C>0$ and $E_i(u,C)<0$.

The derivative alternative on the initial interval gives $E_i(u,0)\le0$, with equality possible only at $u=u_i$ and $i=k$. Indeed, $E_i(u_i,0)=2T_i-\pi$, and
$$
 E_i'(u,0)=(\pi-2iB)H_a'(u)+2iB'(u)(y f(u)-H_a(u))<0 .
$$
Here $u\le z<b$ implies $B<\pi/4$, and $H_a/f$ increases. In this display the derivative is in $u$.

## 6. Why the tests suffice

At a vertex move the scores of negative ends to the other ends of their sides as in Section 4. The geometric sign of an end determines this move regardless of the numerical sign of its score. There is always at least one strictly positive angle left, because the signed sum before transfers was $(d-2)\pi$ and the difference of the angles in a paid pair is strictly positive. We show that the score left here, including any scores received, is nonpositive, with strict inequality except at the original tangent configuration.

* **One type only.** With all sites of type $c$, the capacity $2dD_c(u)\ge(d-2)\pi$ implies $D_c(u)\ge\pi/6$. Thus $H_c(u)<1$ by the pure triple test ($T_0$ or $T_3$) and monotonicity. Use (6) and (8).
* **Mixed and $u\ge z$.** Both $H$ values are strictly below one by (9). The same conclusion holds in any mixed triple with $H_b(u)<1$, since $u\ge u_1$. More generally a mixed vertex has $u\ge u_1$ by the capacity bound below.
* **Higher valence and $u<z$.** If $j$ sites have type $b$, the capacity bound is
$$
 (d-j)A+jB\ge(d-2)\pi/2.
$$
For $d\ge4$, $j\ge2$ is impossible, because $A+B<\pi/2$ and $A<\pi/2$. For $j=1$ we need $3A+B\ge\pi$, so $u\ge m$.
* **Just one $b$ and $m\le u<z$, any valence.** Every positive unpaired $aa$ side contributes strictly negatively. On a positive unpaired $ab$ side we have $\delta_a\ge\delta_b>0$: the two values of $h$ coincide, and $\cosh d_P/\cosh\rho$ is the same on the two sides of the bisector. Thus the smaller disk has smaller $d_P$ in (5). By (6) the combined score is at most
$$
 (H_a-1)(\delta_a-\delta_b)+(H_a+H_b-2)\delta_b<0
$$
by (9). Paired contributions are already strictly negative. Zero angles have zero score.

It remains to treat mixed triples with $i=1$, $u<m$, or $i=2$, $u<z$. There is no negative end **at** such a vertex. With one $b$, a negative $ab$ requires $u>m$, and a negative $aa$ would require $2A+2B>\pi$ using the two remaining sides. With two $b$ sites, a negative $bb$ requires $u>z$, and a negative $ab$ requires $A+3B>\pi$, impossible. Thus the sum of the positive magnitudes at this vertex is $\pi$.

There can still be payments **received**. For $i=1$ only the single $aa$ side could receive a payment, and only for $u>a$. The total $a$ angle deducted is at most $4A-\pi$. For $i=2$ only the two $ab$ sides could receive payments, and only for $u>m$. The total $a$ angle deducted is at most $2(3A+B-\pi)$, bounding even the entire lost angle of each such side. These are exactly the entries $C$ of the table.

Suppose $H_b(u)\ge1$, the remaining case. The $b$ angles have total at most $2iB$ and their score is at most $2iB(H_b-1)$, since a paired contribution is negative. The $a$ angles, after the deductions, total at least $\pi-2iB-C$. Their coefficient $H_a-1$ is negative. Equations (6), (8), (9) therefore bound the total score by $E_i(u,C)$. Section 5 proves the required inequality. Equality requires $i=k$, $u=u_k$. At this value the sum of all capacities is exactly $\pi$, forcing every half to attain its positive cap and every adjacent pair to be tangent.

All original vertices score zero. The sum over the finite change is zero, so every vertex has equality. Section 2 now gives the theorem in the cases satisfying the angle test.


## 7. The finite interval certificate

Run `python3 -I -B check.py` in this directory. No optimization flags, additional libraries, files, network or floating-point operations are used. The expected output is in [checks.txt](checks.txt).

The following disjoint split covers all parameters.

* $q=3$ and the region $n,q\ge32$ are proved in Section 3.
* For $6\le n<64$ even, $4\le q<64$, retain $4q+2n<nq$ and $\min(n,q)<32$. For each of these 1,224 pairs, compare the two open price intervals (4). There are 1,029 successes. The other 195 pairs pass Sections 4–6, with $k=1$ if $n<q$ and $k=2$ if $n>q$.
* Otherwise the smaller order $N$ is below 32 and the other order is at least 64. Use its **reciprocal** as a continuous parameter in $[0,1/64]$. Take $N=q$ from 4 to 31, or $N=n$ even from 6 to 30. The endpoint zero is included only for enclosure. For $N\ge12$ verify $u_*>2/5$ and (4) for the smaller order with $D=u_*-\arctan u_*$. The larger order is handled by Section 3. For $N<12$ verify the angle test, including both mixed types of new triple. This uses 2,413 closed subintervals for the price test and 14,948 for the angle test. Bisection uses both children with their common endpoint included. There is no cutoff on the actual larger order.

Here are details of the certification to help reproduce or replace it.

1. `geom` and `C` implement (1) and (2). `poly` computes the two half-area drops. When the backward step is proved infeasible the code imposes a finite artificial upper bound of 100 on the price, which only strengthens the test.
2. `weight_test` computes the two intersections by determinants in increasing index order and checks strict inequalities with interval endpoints. Equality in $T_k$ is algebraic. The functions $D_c,X_c,H_c$ in the code are `D,X,height`. To avoid division by a vanishing factor it uses
$$
 X_c(u)=v_0\,R((1-c^2)v_0^2),\qquad
 v_0=\frac{u}{c\sqrt{1+u^2}},\qquad
 R(w)=\frac{\arctan\sqrt w}{\sqrt w},\quad R(0)=1.
$$
This follows by taking the tangent of the arcsine. Intersections with $c\le1$ and $1-c^2\ge0$ use the known domain.
3. On a subinterval $[l,r]$ of the strict test, `bound` first accepts if $H_b(l)<1$. Otherwise replace $2iB$ by its upper bound $J$ at $r$, and $C$ by its nonnegative upper bound $K$ at $r$. Check $\pi-J-K>0$ and
$$
 (\pi-J-K)(H_a(l)-1)+J\max(0,H_b(l)-1)<0 .
$$
Use a lower bound on the free angle and upper bounds on the two heights. This suffices since $H_a<1$ throughout, both heights decrease and both angular bounds increase. The left and right arguments use the outside endpoints of their enclosures. The program requires the derivative test on the initial interval of the target index. A depth limit can only stop the run with an error.
4. Endpoints are integer multiples of $10^{-22}$, rounded outward by integer floor and ceiling, with integer square roots. For $R$, decreasing by its integral representation $\int_0^1(1+w t^2)^{-1}dt$, reduce each endpoint by
$$
 R(w)=\frac{2}{1+\sqrt{1+w}}R\left(\frac{w}{(1+\sqrt{1+w})^2}\right)
$$
until the upper argument is at most $1/32$. The alternating polynomial through $w^{16}/33$ has error at most $32^{-17}/35<10^{-22}$. The code uses Horner evaluation with enclosing bounds and subtracts one last unit from the lower endpoint. For $\arctan$ use endpoint monotonicity and $vR(v^2)$, bounding $R$ in the appropriate direction. Machin's formula gives $\pi$. Sine uses degree 25 on $[0,1.1]$ with error at most $1.1^{27}/27!<10^{-22}$, cosine the positive square root, and arcsine the arctangent identity on $[0,1)$. Every comparison for a geometric inequality uses separated bounds. The additional normalization guards on $(p,q)=(3,12)$ are described in [review.md](review.md). A second, optional implementation with different arithmetic is [crosscheck.py](crosscheck.py).

## 8. Relation to the question and prior work

* [L. Fejes Tóth, *Solid Circle-Packings and Circle-Coverings* (1968), pp. 401–409](https://real-j.mtak.hu/5454/7/StudScientMath_04.pdf#page=31) treats solidity and the wider conjecture for trivalent tilings. [G. Fejes Tóth, L. Fejes Tóth and W. Kuperberg, *Ball packings in hyperbolic space*, Section 3](https://arxiv.org/pdf/2202.10797#page=4) explicitly singles out filling the holes of a regular tiling and describes weighted density arguments.
* [G. Fejes Tóth, *Solid sets of circles* (1974), pp. 101–109](https://real-j.mtak.hu/5460/1/StudScientMath_09.pdf#page=107) gives an area-deviation criterion and lists successful cases on pp. 108–109. For instance $(6,8,8)$ covers $(p,q)=(4,6)$. Section 3 uses the classical polygon comparison for the packing case. We make no claim of novelty for that criterion. The additional step is the signed angle comparison at the two ends of a side, with uniform certification of the remaining parameters. For instance $(p,q)=(3,12)$ is handled by the angle comparison.
* [PC-15168, issue 10584](https://github.com/OpenRSI-Foundation/physics-commons/issues/10584) treats an unfilled, one-radius family and a covering. No assertion from that submission is required here. A proof of [strong solidity for a particular regular one-radius tiling](https://hexagonmath.org/pdf/2611.01143v1) addresses another question, with a vacancy.

The result here covers **all** the hyperbolic gap-filled packings in PC-15167. It makes no claim about coverings, arbitrary trivalent tilings, or removing a disk before the rearrangement.


### Equivalent two-order formulation

As a direct corollary, this proves the packing part of [PC-15166](https://openrsi.foundation/openrsi-physics/commons/p/PC-015166/) when there are exactly two polygon types. Indeed all faces have the same edge length by edge-to-edge adjacency and connectedness. Vertex transitivity gives the same multiset of orders $(n,n,q)$ at every vertex, with $n\ne q$. Around an $n$-gon the neighboring orders alternate between $n$ and $q$, so $n=2p$ is even. The angle sum of three regular hyperbolic corners gives $2/n+1/q<1/2$. For fixed orders the corner angles decrease strictly with the common side length by the half-angle formula in Section 3. Thus that length is the one in Section 1. Align one vertex and its three polygons with the constructed tiling. At the other end of each edge the pair of incident orders forces the third order. The remaining sector and the common length fix its polygon, so the alignment extends throughout. Its incircles are exactly the disks of the theorem. This observation leaves the three-order case and the covering question of PC-15166 open.
