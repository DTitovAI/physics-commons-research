# A synchronized choice of twin signs at a coherent interface

Denis Titov · PC-91500 · proposed solution and strengthening

## 1. Result and attribution

The question in [PC-91500](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91500)
([proposal 14437](https://github.com/OpenRSI-Foundation/physics-commons/issues/14437))
has an affirmative answer. A stronger existence theorem than the one requested
is already in [H, Theorem 3.1](https://hexagonmath.org/pdf/2612.01989v1#page=5).
I use H's parity argument. I claim no priority for the existence theorem, the
four-leaf construction or the crossing restrictions. H, Corollary 3.4, counts at
least 48 incidences among 288 labelled prisms. Here is a different guarantee
about **which choices can be fixed before seeing the frames**.

Number the three unordered pairs of axes in each grain in **any** order,
independently. For each pair choose either twin normal $e_i\pm e_j$ as
its reference, also independently. Bit 0 uses this sign and bit 1 reverses
the relative sign. Fix a common variant for a two-level construction in
each grain in advance. A trial $x\in\{0,1\}^3$ selects the same three bits
in the two local lists. It succeeds if any of the three selected simple twins
on either side matches the other side's selected triangular family, defined
below. Thus a trial permits six edge-versus-triangle tests with continuous
fractions. The side of the simple twin is free.

**Theorem.** For every $d>0$, every normal and every relative rotation:

* Among the central trial $000$ and the three simultaneous single flips
  $100,010,001$, at least one succeeds. The same holds around every center.
* At least four of all eight synchronized trials succeed.

In particular, 24 prescribed tests suffice even though the two menus of
signs have been coupled and the common variant on each side preassigned.
These are labelled tests. Successes may coincide as physical states.
Section 5 shows that the two numbers four are sharp **using just the
abstract crossing restrictions**. Geometric necessity is a separate question.

## 2. Geometric inputs

For clarity I detail the reduction and its hypotheses. See
[Zhang and Cui, §§7–11](https://github.com/DelicateNorman/martensite-twin-depth/blob/16e8e321f128d2e9d8fdee93a48fde746c1a8efb/proof.md)
for the background construction and [H, §§2–3](https://hexagonmath.org/pdf/2612.01989v1#page=3)
for the physical sheets, signed contacts and degree. My additional argument begins in §3.

Take an orthonormal tangent frame $X$ and put $Y=RX$. In the first frame
write $v_i=X^Te_i$ and $V_i=v_iv_i^T$, using $w_i,W_i$ in the second.
Compare the normalized metrics $X^T(F^TF-I)X/d$ and their counterparts
in the second grain. Equal metrics allow a proper left rotation aligning
the two tangent images, by extending their isometry with oriented normals.
All gradients here have determinant $\sqrt{1+d}$ by affinity on rank-one
lines. A proper left rotation preserves every laminate set. The resulting
difference annihilates the tangent plane and hence is $b\otimes m$.

Let $\lambda=d/(2+d)$ vary from 0 to the target in $(0,1)$. A signed edge
with fraction $u$ in variant $j$ has normalized metric
$$
 (1-u)V_i+uV_j-\lambda u(1-u)(v_i+\sigma v_j)(v_i+\sigma v_j)^T .
$$
Indeed the pure stretches have equal restricted Gram matrices on
$(e_i+\sigma e_j)^\perp$. After alignment their jump on $e_i$ has squared
length $d^2/(2+d)$, as seen by projecting on the common image of
$e_i-\sigma e_j$ and using equal oriented volumes for the remaining component.
The metric of a mixture subtracts the jump Gram matrix times the fraction product.

Here is also a way to see the independent choice in H, Lemma 2.1.
With common variant $i$, combine the $ij$ and $ik$ edges of signs
$\sigma,\tau$, both at fraction $u$ away from $i$. Their full Gram
matrices differ by a quadratic form proportional to
$$
 (z_j-\sigma\tau z_k)
 \left[z_j+\sigma\tau z_k-
 \frac{2\sigma\lambda(1-u)}{1-\lambda(1-u)}z_i\right]
$$
on vectors $z$. Either factor defines a plane of agreement. Align the children
on it and mix with fraction $w/u$, $0\le w\le u\le1$. The face $u=1$ has
either sign on $jk$ as desired. Thus any three signs work for any fixed
common variant. These sheets are continuous on the closed triangle, including
$u=0$ and the normalized limit $\lambda=0$. For instance use the positive
square roots of the child metrics before alignment. They differ by $O(du)$
near zero strain, and the proper aligning rotation differs from identity
by the same order using an orthonormal basis of the chosen plane.
Thus the mixing correction after normalization is $O(du^2)$, and
the limiting weights are $(1-u,u-w,w)$. At fixed strain the two children
coincide at the apex. All constructions use only two binary levels.

For the degree calculation first take generic frames. Every two of the
six projected axes are independent and each pair of edge lines is skew,
i.e. $V_j-V_i,W_l-W_k,V_i-W_k$ are independent in symmetric two by two
matrices. These finitely many analytic nonvanishings hold on a dense set
of frame pairs. An exact simultaneous example is checked in [check.py](check.py).
At zero strain the two affine triangles agree at their centroids. The difference
on their product has rank three by the skew condition, so the intersection in
parameter space is a segment through the interior. Its ends hit two distinct
facets transversely. Two edges cannot meet by skewness. A pure variant cannot
match throughout the path. Indeed, in a tangent unit direction orthogonal
to its projected axis the other grain has strictly positive mean squared axial
component $a$ over its leaves. At zero this proves separation directly.
At positive strain the averaged cofactor applied to that direction has
squared norm at most $1+d-da$ by Jensen and affinity of minors on each split.
Its pairing with the image under the average gradient is $\sqrt{1+d}$,
so the squared length of the latter exceeds one.

For an edge pair let $C_{ij}(s,t)$ count contacts along the strain path,
where now $i,j$ **index edges** on the two sides. We use [H, Lemma 3.2](https://hexagonmath.org/pdf/2612.01989v1#page=6):
the entries are zero or one, any contact is regular in the two fractions
and strain, and two diagonally opposite entries cannot both be one.
These conditions are invariant under the independent reference flips.
For a check of the crucial exclusion, write $M,N$ for the squared determinants
of the two projected axis pairs and $p,q$ for the products of their fractions
with their complements. The edge determinants give $pM=qN$ at contact.
This makes the metric equation linear in the two fractions and $\lambda p$.
Its last column must be independent of the two edge directions by skewness.
The same determinant relation holds to first order in the kernel of the
linearization, proving regularity. For completeness, here is the scalar test for opposite signs
in H (3.3)–(3.4). Write the first projected pair as $v,v'$ and the
second as $w,w'$. A symmetric form $S$ annihilating the two edge
directions takes constant diagonal values $\alpha$ on $v,v'$ and
$\beta$ on $w,w'$, with $H=\alpha-\beta>0$ after a choice of sign
by skewness. Write $c=v^TSv'$ and $e=w^TSw'$. The two Gram determinants
give $(\alpha^2-c^2)/M=(\beta^2-e^2)/N=\det S$.
Pairing the edge equation with $S$ at contact gives
$$
 D_{\sigma,\tau}=\frac{\alpha+\sigma c}{M}-
 \frac{\beta+\tau e}{N}=\frac{H}{2\lambda pM}>
 \frac{2H}{\min(M,N)}.
$$
But the Gram identities give
$D_{\sigma,\tau}D_{-\sigma,-\tau}
 =(H^2-(\sigma c-\tau e)^2)/(MN)\le H^2/(MN)$.
This excludes simultaneous participation of opposite cells at any
two positive strains on the path.

For generic frames choose the target away from the finitely many contacts.
Let $a_i,b_j$ be bits for the two ends of the initial segment, so exactly two
among the six are one. At a synchronized trial $x$, the six final degrees
modulo two are
$$
 A_i(x)=a_i+\sum_j C_{ij}(x_i,x_j),\qquad
 B_j(x)=b_j+\sum_i C_{ij}(x_i,x_j).                         \tag{1}
$$
All bit operations below are in $\mathbb F_2$. To see (1), take the metric
difference on the product of an edge, a triangle and the strain interval.
On its boundary the sum of local degrees modulo two is zero. The initial
and side faces contribute the segment and contact bits just described.
No pure face contributes. The final face has no boundary zero, so this
calculation holds for its degree even with singular interior roots, by
perturbing the target to a nearby regular value or using additivity of
degree. This is the degree formula in the proof of H, Corollary 3.4.
Any nonzero component certifies success.
## 3. Four preselected trials

Call a vertex detected if at least one component of (1) is one.
Suppose none of the four stated trials is detected. For $i\ne j$, compare
$A_i$ at zero and the $j$th unit vector. Only one entry can change, so
$C_{ij}(0,0)=C_{ij}(0,1)$. Comparing $B_j$ at zero and the $i$th unit
vector similarly gives $C_{ij}(0,0)=C_{ij}(1,0)$. These three entries are
zero since they include an opposite pair. This applies to every off-diagonal
table.

Thus at zero, $a_i=b_i=C_{ii}(0,0)$ for every $i$. At the $i$th unit
vector the off-diagonal contributions to $A_i$ still vanish, giving
$a_i=C_{ii}(1,1)$. Opposite exclusion forces all initial bits to vanish,
a contradiction. Resetting reference signs in both lists gives the same
result about every center.

## 4. Half of the synchronized cube

Suppose at most three vertices are detected. They must meet every closed
radius-one ball by §3. Enlarge their set to three vertices if necessary.
It contains an antipodal pair. Otherwise all pairwise distances are at
most two, and the bitwise majority vertex is within one step of all three.
Indeed the coordinates on which each vertex differs from the majority
are disjoint, and if one differed on two, both others would coincide with
the majority. Its antipode would then have an empty ball.

Permutations and simultaneous bit flips now put all detections inside
$\{000,100,111\}$. Fixing bit $i$ makes each of $A_i,B_i$ affine in
the other two bits. Such a function supported on at most one point is zero.

* For $j=2,3$ the slice $x_j=1$ of both components with index $j$ is zero.
  The slice $x_j=0$ is supported on the pair $000,100$, so is independent
  of $x_1$ as well. In particular each column of $C_{1j}$ is constant
  as its first bit varies, by $B_j$.
* On $x_1=0$ the component $A_1$ vanishes. Thus row zero in each
  $C_{1j}$ for $j=2,3$ is constant across columns too. All four entries
  agree and hence are zero. Exchanging the two grains gives $C_{j1}=0$
  for the same indices.

Consequently $A_1,B_1$ depend only on $x_1$. They too must vanish, since a
nonzero slice would detect four vertices. The vertex $111$ cannot be
detected by any component. This leaves at most the adjacent pair $000,100$,
which misses the ball about $111$. The contradiction proves the second assertion.

To remove genericity approximate the desired frames by generic pairs and
the desired positive strain by nearby noncontact strains for those pairs.
For each trial success is a closed condition, by compactness of the fractions,
continuity and the finite choices of simple side and edge. Both guarantees
are finite unions and intersections of these closed conditions. Thus both
persist, including at tangencies, endpoint coincidences and degenerate frames.
This proves the theorem and gives $A,B\in L_2(d)$ in the question, with a
simple twin in $L_1(d)\subset L_2(d)$ on one side.

## 5. How much can the crossing data prove?

Consider the abstract model consisting only of two initial bits, independent
tables subject to opposite exclusion, and detection by (1). For $a_1=b_1=1$
and just the single entry $C_{11}(0,0)=1$, precisely the four vertices
with $x_1=1$ are detected.

Even allowing unrelated triples $x$ and $y$ on the two sides in each trial,
three trials cannot guarantee detection in this model. The equations now
use $C_{ij}(x_i,y_j)$. The at most three distinct $y$'s lie on an affine
plane $v\cdot y=c$ for some $v\ne0$. Set $a_1=a_2=1$ and all other initial
bits to zero. In both rows of edge indices $i=1,2$, set
$C_{ij}(s,t)=t$ when $v_j=1$ and zero otherwise. If $c=0$ replace $t$ by
$1+t$ on one selected coordinate in both rows. Each nonzero table is a
single full column. Every requested first-side sum in these two rows is
one and the two copies cancel in every second-side sum. All requested
degrees vanish, regardless of $x$.

This proves optimality for certificates from these data. No realization
of the adversarial tables by frames is assumed. Zero degree also allows
physical roots in cancelling pairs. Neither argument asserts that 48
labelled incidences are geometrically attainable in H's counting problem.

## Checks and sources

Run the included Python script with assertions enabled. It verifies the
rational generic example and independently checks the table implications.
It packs the six bits per tested vertex and intersects XOR sums from two
groups of tables. It checks every five-element putative failure set, all
eight four-trial balls and every nonempty library of up to three projected
codes in §5. The proof does not depend on the enumeration.

* Xinglang Zhang and Zhiqing Cui, [problem and background](https://github.com/OpenRSI-Foundation/physics-commons/issues/14437)
  and [fixed version](https://github.com/DelicateNorman/martensite-twin-depth/blob/16e8e321f128d2e9d8fdee93a48fde746c1a8efb/proof.md).
* H is [Four-leaf universality at martensitic grain boundaries](https://hexagonmath.org/pdf/2612.01989v1),
  Hexagon 2612.01989v1, December 2026, author identifier 123456.
