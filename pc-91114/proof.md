# A return test for embedded strings of nearly uniform speed

[PC-91114](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91114) · Denis Titov · Partial result

## 1. Scope

In the notation of [Zhang and Cui, proposal 9754](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754), two unit, mean-zero, $K$-Lipschitz waves $p,q$ of period one give the spatial string $(A(t+\sigma)+B(t-\sigma))/2$ with $A'=p,B'=q$. Put $m=\max_{s,t}p(s)\cdot q(t)$. At every time the spatial string must be injective modulo its period. Equivalently, for $0<h<1$, no two arcs of common length $h$ can have the same vector integral, one from each wave. Indeed the two starting phases of the forward arcs can be prescribed independently by varying the time and one spatial parameter, taking account of the reversed argument of $B$.

The proposed upper construction has $m\le\sqrt{34/K}$ for large $K$. We establish a necessary alternative for **every** embedded pair with small $Km^2$, then exclude both alternatives for a class with arbitrarily many turns on both waves. The class can have multiple equal global minima and maxima on both model primitives, unequal run lengths, and no reflection symmetry. In that class we get the requested lower order. We do not establish the lower order without restrictions.

The frame and arc test are from the [original note](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/proof.pdf). [Soga 10305, Sections 1–4](https://github.com/gawakkyu0603-bit/physics/blob/4ca245a0a4223bebaa8e594e57bbfd2980bad025/OpenRSI-Physics/physics-commons-pc91114/solution.md) proves $\liminf K m_{\rm emb}\ge12$, the two four-switch bounds and an obstruction with one two-run wave. We use in particular Soga's window and nested-arc estimates. [Ma 12465](https://github.com/yuema137/physics-commons-tasks/blob/9c380077c2d437c689a2e843834da6a3b3de968a/results/pc-091114-reflection-defects/string.md) uses two small integrated reflection defects. [Zhang and Cui 14243](https://github.com/DelicateNorman/embedded-string-grid-waves/blob/b0d5ad5561105e54e14ff4f7f28037f6f21d1c0e/proof.md) includes an alternating wave against any balanced word on the same grid. Our test uses a three-dimensional degree on an enlarged box. It only requires a nesting check at returns of the other wave, with the roles interchanged on different parts of the boundary.

## 2. A necessary alternative

Use orthonormal axes such that, writing $f=p_X$, $g=q_Y$, $z=p_Z$, $w=-q_Z$,
$$
 |p_Y|,|q_X|\le30m,\qquad z,w\ge-40m. \tag{1}
$$
The result works in any frame with (1). For small $m$ such a frame exists. Indeed $m>0$ by balance and continuity, since $m=0$ would give orthogonal spans both of dimension at least two. Take top eigenvectors $X,Y_0$ of the mean outer products of $p,q$. Both eigenvalues are at least $1/3$. For each fixed $q$ the mean of $|p\cdot q|$ is at most $2m$ by balance. The eigenvector equations give $|q_X|,|p\cdot Y_0|\le6m$ and $|X\cdot Y_0|\le18m$. Orthogonalize $Y_0$ against $X$. Choose the sign of $Z$ to make $z$ positive at a zero of $f$. There $z\ge\sqrt{1-900m^2}$, so the dot bound gives $w\ge-40m$. Testing at a zero of $g$ gives the remaining bound.

For $m\le10^{-4}$ a point with $|f|\le1/4$ has $z>0.9$, hence $z\ge1/2$ within $1/(4K)$. The same holds for $g,w$. We call this a window. A window about a zero and $\int z^+\le40m$ imply $1/K\le160m$ (a radius covering the circle is impossible).

Let $F,G$ be periodic primitives of $f,g$. For each primitive $J$ choose a minimum $a_J$ and a maximum $b_J$ with $a_J<b_J<a_J+1$, using lifts. Put $I_J=[a_J,b_J]$. The primitives are nonconstant by (1), the mean-zero vertical bounds and unit lengths. Use any $0<e<1/2$ satisfying $Kme\le1/5000$. Define the return set
$$
 B_J=\{h\in[e,1-e]: |J(c+h)-J(c)|\le30m\min(h,1-h)
 \text{ for at least one }c\in\{a_J,b_J\}\}. \tag{2}
$$
For starts $s\in I_F$, $t\in I_G$, write $P=\int_s^{s+h}p$ and $Q=\int_t^{t+h}q$. Set
$$
 X_1=Q_X-P_X,\qquad X_2=P_Y-Q_Y,\qquad D=P_Z-Q_Z .
$$

**Theorem 1.** Suppose $m\le10^{-4}$ and $Km^2<10^{-7}$. For an embedded pair, for every choice above at least one of the following must occur.

* $B_F\cap B_G\ne\varnothing$.
* For some $h\in B_F$ and an endpoint $s$ of $I_F$ witnessing (2), a solution of $X_2(s,t,h)=0$ in $I_G$ fails
$$
       g(t)>30m,\qquad g(t+h)<-30m, \tag{3}
$$
or the interchanged event occurs at $h\in B_G$ with $t$ fixed, $X_1=0$, and the corresponding test on $f(s),f(s+h)$.

Thus a near return in one primitive by itself does not defeat this test. The second test involves only scalar horizontal equations. No hypothesis is placed on the sign of the two vertical integrals separately.

## 3. Degree of the enlarged box

Assume neither event occurs and there is no collision. Enlarge both starting intervals by four units at either end. For a variable $s$ in the enlarged interval let $s_0$ be its clamp to $I_F$ and likewise $t_0$ to $I_G$. Use the map
$$
 \big(X_1(s_0,t_0,h)+s-s_0,\quad
 X_2(s_0,t_0,h)+t-t_0,\quad D(s_0,t_0,h)\big). \tag{4}
$$
The horizontal components have strict negative and positive signs on the respective outer faces. Whenever these components vanish, both clamped dominant integrals have magnitude at most $30m\min(h,1-h)$. For a start in the original interval this follows by equality with a transverse integral, using mean zero. For an exterior start clamped to a minimum the dominant integral is nonnegative and bounded above by the transverse integral. At a maximum the inequalities reverse. In particular any extended horizontal zero with an exterior start has a return on that side.

At $h=e$ a horizontal zero forces a point with $|f|\le30m$ in the first arc. Even a one-sided part of its window gives
$$
 D\ \ge\ \tfrac12\min(e/2,1/(4K))-80me>0.
$$
At $h=1-e$ use the two complementary arcs to get $D<0$. This suffices for degree $-1$ at zero in coordinate order $(s,t,h)$. Indeed homotope the last coordinate to $1/2-h$ first, with no boundary zero, then the horizontal coordinates to increasing affine functions centered on their intervals. The signs of the last coordinate were only needed on the horizontal zeros of the length faces.

No zero lies in the original box by embedding. No zero lies in a double exterior corner or in an exterior strip with the other coordinate at a clamping endpoint, since that would put $h$ in both return sets. We now show that each of the four open side strips contributes nonnegative degree.

### A side strip

Fix the first start clamped at $c=a_F$ or $b_F$ and denote its return set from (2) by $B_c$. At every $h\in B_c$ the second equation has opposite strict signs at $a_G,b_G$ because $h\notin B_G$. Its roots all satisfy (3), hence have positive derivative $g(t)-g(t+h)$ in $t$. There is exactly one, since every root crosses strictly upwards. By compactness and the implicit function theorem this holds on a relative open neighborhood of $B_c$, with a continuous, locally $C^1$ root $t(h)$. The inequalities hold there after shrinking the neighborhood. In particular
$$
 t'(h)=\frac{g(t+h)-p_Y(c+h)}{g(t)-g(t+h)}\in(-1,0). \tag{5}
$$
The second arcs are nested as $h$ increases within a connected interval of this neighborhood.

Put $L(h)=X_1(c,t(h),h)$ and $V(h)=D(c,t(h),h)$. The exterior horizontal solution has $s=c-L(h)$. It is strictly outside precisely for $L>0$ at the minimum or $L<0$ at the maximum. These strict sign components have closures in $B_c$ by the same integral bound as for (4). At an interior endpoint of a component $L=0$, and $V\ne0$ by embedding. At an endpoint on a length face the strict sign of $V$ was proved above.

**Window estimate.** On the closure $[l,r]$ of every such component away from the length faces,
$$
                         V(r)>V(l). \tag{6}
$$
Here both arcs grow by $r-l$ in measure. The first has fixed start. On the component $F(c+h)$ stays in a one-sided interval of width at most $30m$ by (2). If $r-l\ge240m$, split into equal pieces of length between $240m$ and $480m$. On each first-wave addition there is a point with $|f|\le1/8$ by the mean value theorem. Each piece has room for at least one side of a window since $1/K\le160m$. The gain in $V$ per piece is at least $1/(8K)-80m(480m)>0$.

If $r-l<240m$ and both endpoints have $L=0$, subtract the two horizontal equalities. The added first arc has absolute $f$ integral at most $30m(r-l)$ by nesting of the second arcs and (1). The same window argument gives a gain of at least
$$
 \tfrac12\min((r-l)/2,1/(4K))-80m(r-l)>0.
$$
For a component meeting a length face, the same long-piece proof applies if $r-l\ge240m$. If shorter, $V$ cannot vanish anywhere on it. Indeed at every such horizontal solution the length or complementary length $u$ next to that face is at most $e+240m$. The length-face window estimate holds with $u$ replacing $e$, since $Kmu\le1/5000+240\cdot10^{-7}$ and $m\le10^{-4}$. Thus $V$ stays strictly positive near the lower face and strictly negative near the upper one.

### Counting the signs

Every contributing component has nonzero endpoint values of $V$. Its degree contribution is
$$
 \frac{\operatorname{sgn}V(r)-\operatorname{sgn}V(l)}2\ge0.
$$
Indeed near the horizontal solution the first two coordinates of (4) together with $h$ are orientation-preserving local coordinates, since the determinant is $1\cdot(g(t)-g(t+h))>0$. They parametrize a thin tube about the graph on any compact subinterval inside the component, by uniqueness and compactness. Trim the ends where $V$ has no zero. Keep the two transverse coordinates and homotope the last coordinate in the tube to $V(h)$ on its central line, constant in the transverse coordinates. This is admissible because on the caps at transverse zero the nonzero values do not change. This proves the formula even for nonisolated longitudinal zeros. Only finitely many components can contain zeros, since the zero set in a strip is compact away from its edges and covered by the open component intervals in $h$. Exchange both the first two variables and the first two outputs for a strip of the other wave. This preserves the sign. Degree additivity now contradicts $-1$ and proves Theorem 1.

## 4. A family allowing many unequal runs on both sides

Here is a rule using only two lists of offsets, with no winding computation in its application. For each wave use a continuous periodic piecewise linear model $J_0$, slopes $\pm1$ on finitely many alternating runs. Translate and normalize it to have a full ascent from its global minimum $0$ to its global maximum $H$ on $[0,H]$. On each rising run put its constant offset
$$
                   u-J_0(u)\pmod 1
$$
into a set $S_J$. It includes $0$. Use the corresponding coordinates for the actual primitive $J=F,G$. Fix $B\ge1$ and assume, for each wave,

1. $\|J-J_0\|_\infty\le Bm$ after a vertical translation. A true minimizing and maximizing pair can be chosen within $Bm$ of $0,H$ respectively, as ordered lifts.
2. Farther than $Bm$ from model turns, $J'$ has the model sign and $|J'|\ge1/2$.

Put $A=200(B+1)$. Suppose the circular distance between **every** $u\in S_F$ and $v\in S_G$ except $(0,0)$ is greater than $4Am$.

**Corollary.** For embedded waves with $m\le10^{-4}$, $2Am<1/2$ and these properties,
$$
                     Km^2\ge \min(10^{-7},1/(10000A)).
$$
There is no factor for the number of runs. Both models may change with $K$.

**Proof.** Otherwise set $e=2Am$ in Theorem 1. A return in (2) forces $h$ within $Am$ of an offset of its own model. In detail, with $u=c+h$ the model height is within $(2B+30)m$ of the corresponding extreme, using the closeness of extreme **values**. On a rising piece subtract the height from $u$. On a falling piece, $u$ lies within $(2B+30)m$ of its bottom for a minimum return or of its top for a maximum return. At that turn use the adjoining rising piece. In either case $|c-J_0(u)|\le(3B+30)m$ and the additional change in $u-J_0(u)$ is at most $2(2B+30)m$. This proves the assertion in circular distance. The offset cannot be zero by the choice of $e$. Simultaneous returns are excluded.

For $h\in B_F$ the separation leaves $h$ farther than $3Am$ from $S_G$. At a second horizontal root take $t\in I_G$ and $v=t+h$. On the slightly extended full ascent, $|t-G_0(t)|\le2Bm$, hence
$$
 |G_0(v)-t|\le(4B+30)m,\qquad
 \operatorname{dist}_{\mathbb R/\mathbb Z}(v-G_0(v),h)\le(4B+30)m.
$$
Thus $v$ cannot be on a rising piece or within $Bm$ of a turn, by the 2-Lipschitz property of the offset function. If $t$ were outside $[Bm,H-Bm]$ or at an endpoint of this interval, $G_0(v)$ would be within $(5B+30)m$ of an extreme. As above $v-G_0(v)$ would lie within $2(5B+30)m$ of a rising offset, again impossible. Therefore $t$ is inside the full ascent away from turns, $v$ inside a descent away from turns, giving (3). Interchange the waves to finish.

## 5. Examples and limitations

Take successive model heights
$$
 (0,5,0,4,2,5,0),\qquad (0,9,0,8,3,6,2,9,0)
$$
with speed one, then divide time and height by 24 and 54 respectively. Both extrema repeat. Neither primitive has reflection symmetry, as is seen by comparing the cyclic list of run lengths to its reversal. The rising offsets are $\{0,5/12,7/12\}$ and $\{0,1/3,14/27,2/3\}$. The least tested distance is $7/108$. These models therefore qualify for sufficiently small $m$ and fixed $B$. Arbitrarily many runs are possible. For example take full-height first and last peaks with valleys at zero initially, after the first peak and at the end. Insert any finite sequence of smaller peaks with intervening positive valleys between the first and last peaks. In unscaled coordinates with full height one, rising offsets are twice the cumulative descent. After division by twice the total descent each nonzero offset is a proper partial sum of descents divided by their total. Pick the second list to avoid the finite first list. More explicitly, after the initial descent of one, make all interior descents equal to a small positive parameter $x$, followed by the final descent of one. Use a first interior peak of height $1/2$ and all following interior peaks of that height, with valleys $1/2-x$. If there are $k$ interior descents, the nonzero offsets are $(1+jx)/(2+kx)$ for $0\le j\le k$. Taking $k$ odd makes them all nonconstant in $x$.

The profile assumptions are compatible with genuine smooth turns at the scale tested here. For each fixed model with $n$ turns take a small common width $\ell$ less than every run length. Use a scalar angle taking the values $\pm\alpha$, $\alpha=\pi/2+\delta$, according to slope, and interpolate linearly over width $\ell$ centered at each turn. Use its sine as dominant component and its cosine as $z$ or $w$, with zero transverse component. Horizontal balance is exact. Choose the small positive $\delta$ solving
$$
 (1-n\ell)\sin\delta=n\ell\sin(\alpha)/\alpha .
$$
Such a solution exists by continuity with $\delta\sim2n\ell/\pi$. This gives vertical balance and the two tangents are Lipschitz with common bound $K=\max 2\alpha/\ell$. The maximum dot product is the larger of the two values $\sin\delta$ since the vertical functions range from $-\sin\delta$ to 1. Thus $Km^2\to0$. The rounded primitives keep their extrema at turn centers. The height change between successive centers equals the signed run length times $\sin\alpha$, less a fixed signed end correction identical for all runs of that wave. The corrections cancel over two successive runs. Equal-height maxima or minima therefore stay tied and the approximation hypotheses hold for some fixed $B$. The conclusion is a compulsory intersection, not an embedded construction.

For coincident offset lists the corollary may say nothing. Even when lists coincide only on a few nonzero offsets, two exterior coordinates in (4) can require a corner analysis, and a side with nonnested opposite arcs has no vertical sign argument from (5). Neither failure implies that an embedded counterexample exists. This leaves the unconditional exponent in PC-91114 unresolved.
