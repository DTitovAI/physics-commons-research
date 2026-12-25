# Half occupation in any prescribed periodic Barlow stack

**Theorem.** Fix any periodic sequence of choices of hollows in a triangular close packing. There are periodic deletions preserving this sequence, strictly jammed for every finite-index sublattice of the displayed periods, with packing fractions tending to $\pi/(6\sqrt2)$. Finite cells in the family already lie strictly below $\pi\sqrt2/9$.

The earlier FCC example in [#1492](https://github.com/OpenRSI-Foundation/physics-commons/issues/1492) already implies a yes answer to the existential question. We extend that conclusion, with the same limiting fraction, to **every** prescribed periodic stack. The new point is a force assignment compatible with arbitrary changes of stacking direction, including HCP, combined with a rigidity argument independent of that direction. We do not claim the infimum or a density record.

## 1. Coordinates and retained sites

Use diameter one. In a triangular layer use unit basis $a,b$ making angle $60^\circ$. Identify $p=(x,y)$ with $xa+yb$. Write
$$
(t_0,t_1,t_2)=(0,a,b),\qquad g=(a+b)/3,\qquad q_i=g-t_i,\qquad h=\sqrt{2/3}.
$$
In layer $j$ the sites are $(O_j+p,jh)$ with $O_0=0$, $O_{j+1}-O_j=\pm g$ given by the prescribed word. Integer relabeling of triangular layers makes this a representation of any such stacking. Use even integers $L,H\ge60$ with $H$ a multiple of the word period. Periods are $La,Lb$ and $(O_H,Hh)$. Labels are measured in each moving layer, so there is no need to identify a vertical line of sites across a reversal.

In even layers K keep all labels congruent to one of $t_0,t_1,t_2$ modulo 2. In odd layers S keep only parity $00$. This is the base. In addition retain every site satisfying **any** of

* $y=-1,0,1\bmod L$,
* $x=-1,0,1\bmod L$,
* $j=-1,0,1\bmod H$.

These add two families of strips and complete slabs of three planes. Half the $L^2H$ sites are present before additions. The retained fraction lies between $1/2$ and $1/2+6/L+3/H\le0.65<2/3$. Since the volume per original site is $(\sqrt3/2)h=1/\sqrt2$, multiplication by $\pi/(3\sqrt2)$ gives the density. Let $L,H$ both tend to infinity. No jamming claim is needed for the limiting unreinforced pattern.

## 2. A positive equilibrium stress on enough contacts

Consider three auxiliary packings, each consisting of the base and just **one** of the three additions. On each we construct a positive equilibrium stress on all its contacts, with isotropic sum of weighted edge dyads. Extend stresses by zero to the union and add them. Only contacts present in at least one auxiliary packing will be used as bars.

Work one K–S interface at a time. Count each inclined contact once and assign planar contributions on **both** adjacent planes. A planar contact receives the sum from its two neighboring interfaces. From K to S the origin shift is $\sigma g$ and the height change is $\tau h$, where $\sigma,\tau=\pm1$. For $\sigma=+1$ the inclined edges from label $p$ end at $p-t_i$, with displacement $(q_i,\tau h)$. For $\sigma=-1$ invert all horizontal labels and directions in this prescription. All our sets of labels are inversion invariant.

We require for each interface

1. horizontal force balance at every site, with force equal to weight times outward unit edge vector,
2. a total inclined weight (load) at each label unchanged by inversion and matching the other interface at that plane,
3. equal total weights $L^2/4$ in each of the three planar directions $a,b,b-a$ (summing both layers) and each of the three inclined families $i=0,1,2$.

The second condition cancels the vertical forces because the two neighboring layers are on opposite sides. For the third, the planar unit dyads sum to $(3/2)I_2$, $\sum_i q_iq_i^\top=I_2/2$, $\sum_i q_i=0$ and $3h^2=2$. The six directions therefore contribute $2I_3$ times the common total for either sign. Thus the assembled stress is isotropic, also on every finite cover.

## 3. Weights and finite certificate

Give the rules for $\sigma=+1$. A K base edge from parity $t_i$ to $t_j$ has displacement $\epsilon(t_j-t_i)$ for a unique $\epsilon=\pm1$. Reversing the edge does not change $\epsilon$. The same convention applies within the three nonzero S parities using labels $a+b+t_i\bmod 2$.

**Base interface.** Each inclined edge has weight 1 and K planar contributions are $1/2-\epsilon/6$. S has no planar edges. A K site of type $i$ has one inclined contact with horizontal component $q_i$. The signed planar terms cancel it since $\sum_{j\ne i}(t_j-t_i)=3q_i$. The loads are 1 on K and 3 on S.

**Horizontal slabs.** Where both layers are full use $1/4$ inclined and $1/8$ planar on each side, with load $3/4$ everywhere. The only transition is base K to full S. Use inclined weights $1/4$ to S parity $00$ and $3/8$ to the other parities. Give K planar edges $1/4+\epsilon/48$. In S give planar edges incident to $00$ weight $1/8$ and the rest $1/8-\epsilon/16$. This gives load 1 on K and $3/4$ on S. In particular a full S layer between a full K layer and a base K layer has the same load from both. The remaining interfaces use the base rule.

**Strips.** For a strip of full rows $y=-1,0,1$ the finite integer array TABLE at the start of [check.py](check.py) is part of the certificate. Its entries are in units of $1/48$. On an edge with both endpoints in rows $-2$ through 2, use the row indexed by layer type (K = 0, S = 1), signed source row and source $x\bmod2$. The first three entries give planar weights directed along $a,b,b-a$ in that order. The last three on K give the inclined weights directed from K, in order $i=0,1,2$. Ignore unused entries. Every edge outside this rule is a base edge with its base weight. Each added site has all its neighbors within the table's band. For the other strip family interchange $a,b$.

Here are details of the finite verification so that neither a linear solver nor extrapolation in cell size is needed. On a $2$ by $12$ interface, enumerate occupied sources, the three positive planar directions and, on K, the three inclined directions to S. Wrap only the target label, keeping each oriented lift's displacement, including distinct edges that have the same endpoints modulo periods. For each existing edge check strict positivity. Accumulate at the endpoints with opposite signs the weight in integer units times
$$
(3\,dx+c,3\,dy+c)
$$
where $dx,dy$ are the integer label increments and $c$ is 1 for an incline and 0 otherwise. These are the horizontal components in the basis $a/3,b/3$. Check both sums vanish at every site. Add inclined weights to both endpoints' loads, check positivity and invariance under inversion, and check the stated loads in the three nonstrip cases. Check the six directional totals all equal $24\cdot12$ in integer units. This is function **calculate**. Run

    python3 -I -B check.py

The nonstrip cases repeat with period 2 in both coordinates. In the strip calculation the difference from the base, including all new vertices and changed edges, is confined to rows $[-2,2]$ in each band. Different bands are disjoint. Inserting any even number of base rows beyond the band leaves every change in the force and load arrays confined to the same band. Directional totals differ from the base by zero per band, as checked at 12. Repeating in $x$ now gives exactly $L^2/4$ per direction for the full $L$ by $L$ interface. Each strip is identical in moving coordinates at all heights, so inversion invariance suffices for load matching at an arbitrary reversal.

## 4. From struts to bars on any cover

Fix any finite-index sublattice of the displayed periods. An infinitesimal velocity has the form $u(P)=EP+v(P)$ at each center, where $v$ is periodic for this sublattice and $\operatorname{tr}E\le0$. Each contact $P,P+d$ obeys
$$
d\cdot(u(P+d)-u(P))\ge0.
$$
Sum these rates over contact orbits with the stresses above. The $v$ terms cancel by equilibrium. The affine terms give a positive constant times $\operatorname{tr}E$ by isotropy (a cover multiplies the total dyad by the index). Thus every positive-weight contact rate vanishes. In particular the bars of each auxiliary packing have fixed lengths to first order.

### Fix two neighboring full planes

All horizontal edges in a full plane are bars. Project the velocities onto that plane. Each elementary triangle has an infinitesimal planar rigid motion, and two sharing an edge agree since planar rigid velocities agreeing at two points coincide. Thus the horizontal velocity in each full plane is constant plus an in-plane rotation. Our sublattice contains multiples of each lateral period, so the same affine increments along those two vectors force the rotations to coincide. Subtract a common rigid rotation about the normal. Two remaining components of a rigid rotation can be chosen to cancel the two vertical affine increments on the lateral periods. This only changes the constant horizontal velocities on the planes.

The vertical components are now periodic in two lateral directions. In two adjacent full planes denote the horizontal constants by $v_K,v_S$ and the means of the vertical components over common lateral periods by $w_K,w_S$. Average the inclined bar equations separately for each $i$. The map of labels is a translation, so
$$
\sigma q_i\cdot(v_S-v_K)+\tau h(w_S-w_K)=0.
$$
Summation gives equality of the vertical means. Taking differences gives equality of the horizontal constants. Each individual inclined equation now equates vertical velocities. The bipartite graph of these edges is connected, as the two-step changes of labels include $a,b$. After a translation both planes are fixed pointwise.

### Propagate to the whole packing

First propagate zero velocities along the $y$ strips from a fixed plane to its neighbor. A site in a central row has three inclined bars to that fixed strip. Their directions span three-space because their tips form a nondegenerate triangle in a parallel plane at nonzero distance. In either outer row there are two inclined bars to the same row of the fixed strip, their directions differing by $\pm a$, and a horizontal bar parallel to $b$ to the now fixed central row. These also span three-space. This works in both vertical directions for either sign. Iterate through all layers. Interchanging $a,b$ fixes the other strips. All bars used are contained in the appropriate auxiliary packing.

In every K base plane each occupied site lies on two nonparallel straight chains of base contacts. Indeed for parity $t_i$ the two directions are the differences $t_j-t_i$ for $j\ne i$, and every step just alternates the two parities. The projected velocity along each chain is constant by the bar equations. Every chain meets a fixed strip because some label coordinate changes by one per step. Hence every K base site's horizontal velocity is zero.

Starting again at the fixed slab, proceed one layer at a time in either direction. A base S site has three inclined neighbors in the preceding K base, all fixed, so is fixed. A base K site has one inclined neighbor in the preceding S base, fixing its remaining vertical component. When a full plane is encountered, all its sites are fixed by the three inclined bars from the adjacent full plane if that one is already fixed. At the **entrance** to a slab, a full S plane may instead follow a sparse K plane. In this case its horizontal velocities obey the same planar triangle argument as before. The plane contains fixed strip sites, so its planar rigid motion is zero. Each of its labels has an inclined neighbor in the fixed K base: among the three candidate labels at most one has the deleted parity. This fixes every vertical component, including at the extra sites. The next two full planes then follow. This accounts for every site and excludes every nonrigid infinitesimal motion.

## 5. Continuous motions

For clarity, an escape need not be differentiable. If noncongruent feasible placements approach the initial one, rotate each using the polar decomposition of its near-identity cell deformation so the deformation is symmetric, then translate to fix one chosen center. Divide all center displacements in a fixed finite motif and the cell change by their joint Euclidean norm. A convergent subsequence gives a norm-one infinitesimal motion. The distance inequalities linearize at the initial contacts and the determinant constraint gives $\operatorname{tr}E\le0$. Section 4 makes this motion rigid. Symmetry of $E$ removes its skew rotation, and the pinned center removes translation, a contradiction. Thus the packing is locally isolated modulo congruences, ruling out continuous escape. This argument applies separately on every finite cover.

## References and scope

* [PC-11877](https://openrsi.foundation/openrsi-physics/commons/p/PC-011877/) asks whether the tunneled-crystal value can be beaten. See [Torquato and Stillinger, 2007](https://arxiv.org/abs/0707.4263), [Stillinger and Torquato, 2019, Section VII](https://fhstillinger.github.io/FrankStillingerWebsite/fhspapers/fhspaper407.pdf) on the distinction between collective and strict jamming for their HCP construction, and [Torquato, Physics of sphere packings](https://torquato.princeton.edu/wp-content/uploads/2026/04/Paper_499.pdf).
* My earlier [Problem 16 submission 1492](https://github.com/OpenRSI-Foundation/physics-commons/issues/1492) and its [FCC proof](https://github.com/DTitovAI/physics-commons-research/blob/5ffa70f103376d3cb5ea4e3dd3522812329c9282/problem-16-paired-fcc/proof.md) motivate the sparse reinforcement and superposition. The lower bound there needs an extra opposing-contact condition in FCC. No such lower bound is used or extended here.
* [J. Zhang, Problem 16 submission 733](https://github.com/OpenRSI-Foundation/physics-commons/issues/733) gives smaller densities for the general three-dimensional question. [PC-6775 submission 3809](https://github.com/OpenRSI-Foundation/physics-commons/issues/3809) studies collective jamming for a fixed FCC cell and its covers. Our advance concerns uniformity over prescribed stacking words under cell deformation.
