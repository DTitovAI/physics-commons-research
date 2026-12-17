# Bounded transport with a hidden change of count

Denis Titov (Independent researcher) · PC-6508

**Theorem 1.** There is a simple stationary ergodic point process of intensity one on the plane with deterministic separation and covering radii. It admits a jointly stationary bijection from a uniformly shifted unit square lattice moving every site by a bounded distance. There are two copies with the same law whose configurations coincide outside a fixed disk and whose counts inside differ by one on an event of positive probability.

The numerical radii here are deliberately loose. The original existence problem has an affirmative answer in [Jing-Hong Han, #460](https://github.com/OpenRSI-Foundation/physics-commons/issues/460). His [construction](https://github.com/youn34756-ship-it/PC-006508/blob/7c60b904356e/Proof.md) uses a chain of nested squares, increments with positive joint probability, and reservoirs with arbitrarily many points in one cell. We retain the first two ideas. We transport *fractions* of a count, correct the divergence modulo one, and then lift it to a local integer matching. This removes both unbounded concentrations and unbounded displacements. The method also gives a quantitative [prediction theorem](prediction.md).

## 1. A stationary bounded flow

On the auxiliary grid $\mathbb Z^2$ use edges directed right and up. Write $\partial_j f(z)=f(z)-f(z-e_j)$ and $\operatorname{div}F=\partial_1 F_1+\partial_2 F_2$. Offset the partition into squares of side $2^n$ by a coherent uniform residue modulo $2^n$ in each coordinate. Two independent streams of fair bits give this law. Each square $B$ of side $s=2^n$ has parent $P$ of side $2s$. Write $u_x,u_y$ for the one-dimensional uniform **probability masses** on the two projections of $B$, and $v_x,v_y$ for those of $P$. For $h_j(i)=\sum_{r\le i}(u_j(r)-v_j(r))$ define
$$
 Q_B(i,j)=(h_x(i)u_y(j),\,v_x(i)h_y(j)).
$$
Only internal edges of $P$ are used. Since $|h|\le 1/2$,
$$
 \operatorname{div}Q_B=|B|^{-1}1_B-|P|^{-1}1_P,\qquad
 |Q_{B,j}|\le 1/(2s).
$$
Here $|B|$ counts sites. Each directional difference of its own component is at most $1/(2s^2)$ in absolute value.

Independently for every square at every level take $Z_B$ uniform on $[-1,1)$. Put
$$
 V=\sum_{n\ge0} 2^n b_n\sum_{B:\,\mathrm{side}(B)=2^n} Z_B Q_B,\qquad
 b_n=32\,2^{-n/2}.
$$
At most four terms per level can contribute to each edge. Thus $\|V\|_\infty\le 2\sum b_n<219$ and $|\partial_j V_j|\le2\sum b_n/2^n<100$. The construction is covariant in distribution under all integer translations.

## 2. Real flows to integer counts and to matchings

We give the argument with general bounds $|\partial_j V_j|\le H$ and $\mathbb E|V(0)|^2<\infty$, since a second application will not have a uniform bound on $V$.

Conditional on the flow, choose a field $\eta$ on directed edges in the circle $\mathbb R/\mathbb Z$ with
$$
                  \operatorname{div}\eta=-\operatorname{div}V\pmod 1.
$$
Use independent uniform vertical values and an independent uniform horizontal starting value at column zero in each row. Solve in both horizontal directions by the recurrence for the horizontal difference. The starting values stay independent uniform conditional on all vertical values when the starting column changes. In fact adding **any** fixed circle flow $q$ gives the same recipe with the right hand side increased by $\operatorname{div}q$. This follows by translating the independent coordinates and using uniqueness of the recurrence. The recipe is measurable and translation covariant in law. Use representatives in $[0,1)$ and put $F=V+\eta$. Its divergence is integer.

For clarity, the following second rounding leaves even the integer divergence unchanged. Modulo one, $F$ is divergence free. Choose a circle potential $p$ with
$$
             (\partial_2 p,-\partial_1 p)=F\pmod 1 .
$$
Integrate the two indicated differences from a uniform starting value at zero. Equality of the mixed differences is precisely the divergence equation. Every closed grid walk is a sum of elementary squares with signs, so integration is independent of path. The conditional law is translation covariant since any new starting value differs by a fixed circle translation. Lift $p$ to $[0,1)$ and set $G=F-(\partial_2 p,-\partial_1 p)$ in real arithmetic. Then $G$ is integer, $\operatorname{div}G=\operatorname{div}F$, $|G_j-V_j|<2$, and $|\partial_j G_j|\le H+3$. The last bound uses a difference of two representatives of $\eta$ and a difference of two first differences of $p$.

Tile the plane by cells $32z+[0,32)^2$. Each contains 1024 unit lattice sites. Split them in fixed order into two groups of $C=512$ sites. For the first group on each row, label its sources in cell $i$ by $Ci,\ldots,C(i+1)-1$. Send precisely the labels in
$$
                  [Ci+G_1(i-1,j),\,C(i+1)+G_1(i,j))
$$
to cell $(i,j)$. Use the same rule in each column for the second group and $G_2$. We only use $H\le100$, so the intervals have lengths between 409 and 615 and partition all integer labels on each line. In particular there is no boundary condition at infinity. The target count is exactly $1024+\operatorname{div}F$. Place the incoming labels in fixed order (horizontal first, then vertical, increasing labels within each) at the first slots in a fixed ordering of the $40\times40$ grid of subcell centers. Use optional independent jitters of length at most $1/10$ at each slot, sampled even at unused slots. These choices depend geometrically only on the total count and the slot marks. There are more slots than required. Separation is at least $0.6$ and every cell is occupied.

For the stated $b_n$ each component of $G$ has magnitude below 221. Hence the source cell is at most one step away and each match has length below 72. For the general square-integrable case the squared distance summed over targets of cell zero is at most
$$
    C_1(1+|G(0)|^2+|G_1(-e_1)|^2+|G_2(-e_2)|^2)
$$
for a numerical $C_1$, by the interval endpoints and bounded counts. By stationarity the expected outgoing sum equals the expected incoming sum (sum by cell offset and translate). This proves finite mean square cost.

Translate the entire construction by a uniform independent $U\in[0,32)^2$. Reindexing by the cell carry proves joint stationarity under real translations. The source lattice has uniform shift $U\bmod1$, and the expected count per cell is 1024 by stationarity of $G$. Integration over $U$ gives intensity one.

## 3. Invisible change

Take the ancestry $B_0,B_1,\ldots$ of the auxiliary origin. Replace $Z_{B_n}$ by $Z_{B_n}+1/(2^n b_n)$ modulo the interval of length two. Conditional on the grid this preserves the joint law. With probability at least
$$
               1-\sum_{n\ge0}\frac{1}{2^{n+1} b_n}>0.94
$$
there is no wrap at any level. Then $V'-V=\sum Q_{B_n}$ has divergence $1_{\{0\}}$, by telescoping and the vanishing uniform mass at infinity. Use the same vertical and initial horizontal circle values in both constructions. On this event the recurrence gives the same $\eta$ everywhere. Use the same slot marks and shift. Thus only one slot in cell zero is added. The second rounding can change source labels elsewhere but has no effect on any other point position. Cell zero fits in the fixed disk of radius 100 centered at zero. If the interior count were a measurable function of the exterior, both samples would satisfy the same formula almost surely, an impossibility.

## 4. Ergodicity of the point process

The offset action is ergodic since each finite residue pair is acted on transitively and cylinder functions are dense. Generate the independent square marks from independent identically distributed stacks at their lower corners and include the independent slot marks in this product field. The joint base is ergodic. Indeed for cylinder tests, averaging over integer translations in large squares gives the product of the means by disjointness of finite mark supports except at finitely many translations, and uniform averaging of residues.

Conditional on the base, tests on two finite windows of $\eta$ with sufficiently separated vertical coordinates are independent. They use disjoint rows of horizontal seeds and disjoint pairs of adjacent rows of vertical variables. Thus the averaged correlations of bounded cylinder tests equal those of their conditional means up to a term tending to zero. The conditional law is covariant, so the latter averages tend to products by base ergodicity. Approximation proves ergodicity of the extension. The unlabeled configuration uses no potential $p$. It is a factor of this extension with the uniform cell translation. An event invariant under all real translations first has constant conditional indicator almost surely at fixed offset by the cell translations, then is constant by translations of the offset torus. This proves the claim.
