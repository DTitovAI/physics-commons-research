# The half-exit transport optimum is strictly too small for moving a cubic crystal

Denis Titov · PC-91423 · partial result

Let $a=1/\sqrt2$ and $b=1-a$. For the unrestricted nearest-neighbor paths in [PC-91423](https://github.com/OpenRSI-Foundation/physics-commons/issues/14089) I obtain
$$
 \boxed{\displaystyle 1+2b/3<C_*\le 2-a.} \tag{1}
$$
The left endpoint is $1.1952621458\ldots$, improving $1+a/4=1.1767766952\ldots$. The upper bound is unchanged. The new endpoint is the exact price of a two-leg mass-transport relaxation using the half-exit shapes. I also show that **no sequence** at the required energy scale approaches that price. The strict gap is nonquantitative. The exact constant remains open.

[Zhang and Cui, version b701f57](https://github.com/DelicateNorman/crystal-hop-budget/blob/b701f5781493ba559a432bf25f5183142248f7dc/proof.pdf) give the barrier, half-exit structure, initial transport bounds and upper path. I use their barrier asymptotic and upper bound, detail the needed stability extension of their §§3–4, and sharpen their §5 argument by a two-sided ramp and a corner correction. The last step uses two different potentials at two nearby stops.

## 1. Conventions and near-half structure

Coordinates are $(x,y,z)$ with $x$ axial. Scale positions by $1/n$, counts of changed sites by $1/n^2$ and costs by $1/n^3$. Potentials are extended by clipping each coordinate to $[0,1]$. A function separately 1-Lipschitz in its active coordinates has a change of sum, in these units, bounded above by the normalized number of hops along those coordinates. More explicitly its value at each site enters the sum divided by $n^2$, and one hop changes that by at most $n^{-3}$. Potentials may differ between successive legs. The signed measure of a state is the occupied set minus the initial cube in these conventions. Its final value converges to the difference of unit faces at $x=1,0$. Transverse tests have exactly zero total change and axial travel costs at least one.

Write $u$ for the number outside the initial cube divided by $n^2$. We need the following near-half version of the face description. Let $e\downarrow0$, $1/n=o(e^2)$, with peak excess at most $(2\sqrt2-2+o(e^2))n$. Suppose
$$
 1/2-e-O(1/n)\le u\le 1/2 .
$$
Up to $O(e^2)n^2$ site errors, the changes consist of

* a whole face removed except for a rectangle $D$ on it,
* an exterior rectangle $F$ one step beyond a face, with footprint on that face.

The two faces can differ. Both rectangles have sides $a+o(1)$ and, for $F$ with scaled lengths $p,q$,
$$
 p+q\le 2\sqrt u+O(e^2). \tag{2}
$$
All errors are uniform over the indicated states. In bounded Lipschitz integrals we can pass to the continuous rectangles with error $O(e^2)$, including the normal offset of one site.

**Proof.** Write $D_0$ for the occupied interior and $l$ for the number of totally missing coordinate lines in the initial cube. Cutting the exterior off successively by six planes gives layers of sizes $v_i$, of total size $un^2$. The energy counts runs along coordinate lines. Restoring each cut adds at least the two tangential run counts of its layers, and any excess counts extra normal runs. Consequently
$$
 P(S)\ge P(D_0)+\sum_i P_2(S_i)\ge 3n^2-l+\sum_i2\sqrt{v_i}.
$$
The planar bound counts nonempty rows and columns.

In the intersection graph of the missing lines, three pairwise intersecting lines meet at a site and each edge is in at most one triangle. Delete one edge per triangle. The resulting triangle-free graph has $E$ edges and its original lines cover $nl-E$ sites by inclusion-exclusion. For a maximum-degree vertex let $A$ be its neighbors and $B$ all the rest. Then $A$ is independent. Summing degrees over $B$ gives $E\le |A||B|-E_B\le l^2/4$, where $E_B$ counts edges within $B$. Since $nl\le3un^2$, the inequality $un^2\ge nl-l^2/4$ yields $l\le(2-2\sqrt{1-u})n$.

The available slack in the energy bound is at most
$$
 n[2\sqrt2-2\sqrt{1-u}-2\sqrt u+o(e^2)]=O(e^2 n).
$$
Thus $l$ is within $O(e^2 n)$ of its upper bound, all excess runs together are $O(e^2 n)$, and $\sum\sqrt{v_i}\le n\sqrt u+O(e^2n)$. In particular $l^2/4-E=O(e^2 n^2)$ and only $O(e^2n^2)$ holes lie outside the union of missing lines.

Both graph parts have size $(b+o(1))n$. The number of missing cross edges is $O(e^2n^2)$. All but $O(e^2 n)$ vertices in either part miss at most $n/100$ neighbors across. Any two such typical vertices of $A$ have order $n$ common neighbors, forcing their lines to be parallel and coplanar (two nonparallel coordinate lines have at most one common transverse line). Take two such lines. Their common neighbors are perpendicular in that plane. Every other typical line of $A$ meets at least two of those common neighbors and hence belongs to that family in the plane. Every typical line of $B$ similarly belongs to the perpendicular family there. Discarding the exceptional lines costs $O(e^2 n^2)$ sites. The complementary product of the surviving row and column sets therefore represents the occupied part of this plane to that accuracy. An interior plane would split order $n^2$ normal lines or require order $n^2$ additional holes. Hence it is a face. Among the occupied product rows one can choose a single-run row with $O(e^2 n)$ errors by averaging, since at most $O(e^2 n)$ lines split. The same holds for columns. Replacing the product factors by these intervals costs $O(e^2 n^2)$.

For the exterior, $un^2\le\sqrt{\max v_i}\sum\sqrt{v_i}$ concentrates all but $O(e^2 n^2)$ sites in one layer. Its row and column counts sum to at most $2n\sqrt u+O(e^2 n)$ and their product exceeds its size by at most $O(e^2 n^2)$. The same interval argument proves the rectangle description and (2). At the cut of this layer all except $O(e^2 n)$ of its occupied normal lines must connect continuously to the retained side, by the excess-run bound. A farther layer would require another order $n^2$ exterior sites. For the same reason only $O(e^2 n^2)$ sites can overhang the original face. Clipping to its footprint proves the claim. If both changes occur at the same face, these supporting neighbors imply $D$ and $F$ coincide in the limit.

## 2. Cost from one stopped state

Take a subsequential limit at $u\to 1/2$ as above. We get two side-$a$ squares. We prove a cost at least $1+2b/3$ and identify the only possible transverse placements at equality.

### 2.1. Different normals and transverse normals

If the normal axes differ, choose a transverse normal of one of the two faces. Use distance from that endpoint in the corresponding coordinate. If the removed face has this normal, the exterior square contributes at least $a/4$ and the missing sites contribute zero. In the other case, the missing sites contribute at least $1/2-(1-a/2)/2=a/4$ and the exterior square contributes zero. The round trip doubles this. Opposite faces on a common transverse axis cost at least one in that axis by the coordinate itself.

For a common transverse face, call it $y=0$ and denote the common square's axial interval by $[s,s+a]$. The round trip in $z$ costs at least $b/2$ by distance to the center of its $z$ interval. Indeed the full face contributes at least $1/4$, and the two squares together contribute $a/4$. In the remaining coordinates the stopped and final changes are
$$
 d\mu=(2a\mathbf1_{[s,s+a]}(x)-1)\,dx\,\delta_0(dy),
 \qquad d\nu=(\delta_1-\delta_0)(dx)\,dy.
$$
On the first leg take $x-2(x-s/b)_+$. Beyond the baseline $x$ this adds
$(1-s/b)^2-2a(s+a-s/b)^2=(b-s)^2/b$.
On the second use $x-G$ with $H=s/(2a)$ and
$$
 G=H+\operatorname{clip}\left(2(x-s)_+-H,\;-(H-y)_+,\;(H-y)_+\right).
$$
Here clip confines its first argument between the two limits. The $x$ slopes of $G$ are 0 or 2 and its $y$ slopes have magnitude at most 1. On $y=0$ this is a ramp from 0 to $2H$ over $[s,s+H]$. The gain is
$$
 \int G\,d(\mu-\nu)=2Hs-(2a-1)H^2-H^2=s^2/(2a).
$$
In fact the two endpoint values differ by $2(H-y)_+$, accounting for the last subtraction. Using both ends halves that penalty compared with shrinking from only one side. Minimizing the sum in $s$ gives a total at least
$$
 1+b/2+b^2/(b+2a)>1+2b/3 .
$$

### 2.2. Both normals axial

In the transverse unit square the signed change has density
$\mu=\mathbf1_D+\mathbf1_F-1$. We need a one-leg test of size at least $b/3$. For each of the four interval starts $t\in[0,b]$ put $d=\min(t,b-t)$. The sum of the two coordinate tents $\min(v,1-v)$ gives by integration
$$
 3/2-2a+a\sum d(b-d).
$$
If this exceeds $b/3$ we are done. Otherwise each $d<0.08$, since $d(b-d)$ increases up to $b/2$ and $a(0.08)(b-0.08)> b/3-3/2+2a$. The same inequality, using $b-d>b-0.08$, gives $\sum d<0.08$. If the squares are near the same end on any axis, the absolute first moment there is at least $b/2-0.04>b/3$.

By reflection the remaining squares are near lower left and upper right. Let $D_1,D_2$ be the respective maximum offsets of their two sides from those corners. Set $L=b-D_2$, $R=a+D_1$. Start with $\phi=-|y-z|$. Its integral against $\mu$ is at least
$$
 b/3-a(D_1^2+D_2^2).
$$
Indeed on a square whose starts differ by $q$ in absolute value, the integral of $|y-z|$ is $a^3/3+a q^2-q^3/3$. Now use
$$
 -\max\{|y-z|,\ 2L-y-z,\ y+z-2R\}.
$$
This is 1-Lipschitz in each coordinate. It agrees with $\phi$ on the positive overlap contained in $[L,R]^2$. On the missing strip of width $D_1$ along the more displaced low side and length $L$ from the corner, the improvement is
$$
 \int_0^{D_1}\int_0^L 2(L-\max(v,w))\,dw\,dv
 =D_1L^2-D_1^3/3.
$$
Use the reflected strip at the high corner as well. For $D_1>0$ this improvement strictly exceeds $aD_1^2$, because
$(b-0.08+D_1)^2-D_1^2/3-aD_1>0$ on $[0,0.08]$ (decreasing there, positive at the end). The reflected statement holds for $D_2$. Thus equality requires **exact opposite corners**. Reversing the test on the return leg gives the stated bound.
### 2.3. Sharpness if the intermediate paths are discarded

For the rear $D=[b,1]^2$ and front $F=[0,a]^2$ the positive part of $\mu$ is the overlap square of side $a-b$, and its negative part is two opposite missing squares of side $b$. Each missing square has area half the overlap. Couple each missing square uniformly to the nearer half of the overlap cut by $y=z$ (use the same sign of $y-z$). In that direction one coordinate increases and the other decreases, with no crossing of the diagonal. The transverse distance is exactly the increase in $\phi$. Match common sites in projection without transverse motion. This transports the removed rear part to the front square with axial cost $1/2$ and transverse cost $b/3$. For the other leg transport the remaining rear square to the unfilled front by reversing the transverse pairing and matching the common projection. This proves sharpness for the relaxation that charges only the two transport distances, ignoring paths between the three macroscopic states.

## 3. A second stop rules out equality

Suppose a sequence with $n\to\infty$ has normalized lengths tending to $1+2b/3$ and peak excess at most $(2\sqrt2-2+o(1))n$. Stop first at $j=\lfloor n^2/2\rfloor$ outside sites, calling this state $V$. Pass to a subsequence. By §§1–2 the limiting faces are axial with exact opposite corners. Reflect the two transverse coordinates so that the **exterior** square is $[0,a]^2$.

Choose $e=e_n\downarrow0$ slowly enough that the barrier error divided by $n$ and $1/n$ are $o(e^2)$, and that the normalized symmetric differences at $V$ from the limiting patches, discretized on their faces, are $o(e^2)$ also. Such a choice exists by the convergence just established. Let $U$ be the last visit to $\lfloor(1/2-e)n^2\rfloor$ outside sites before $V$. All states from $U$ through $V$ satisfy §1.

**Why the labels persist.** Every subsequential limit of any choice of a state in this segment has the equality geometry of §2, since the same length bounds apply on the two sides of that state. Therefore the whole segment is uniformly $o(1)$ in normalized site difference from the finite set of such labeled configurations. Otherwise a subsequence of bad states and compactness of the face and rectangle parameters contradict that assertion. Distinct configurations in this finite set are separated by a positive limiting normalized site difference. A hop changes only two sites. Thus the face and corner labels cannot change within the segment. In particular at $U$ the exterior rectangle starts at $(s,t)=o(1)$ with $s,t\ge0$, and the surviving interior rectangle lies near $[b,1]^2$.

**Two tests.** Fix $\rho=1/5$. With $v=\max(y,z)$ and $w=\min(y,z)$ define
$$
 h=2(\rho-v)_+,\qquad g=\min((v-\rho)_+,(\rho-w)_+),\qquad W=h+g .
$$
Use $\phi-h$ up to $U$, $\phi+g$ from $U$ to $V$, and $-\phi$ from $V$ to the end. All three are separately 1-Lipschitz. In the low corner $\phi-h=y+z-2\rho$, and in the mixed strip $\phi+g$ equals either $w-\rho$ or $\rho-v$. Elsewhere the unmodified pieces apply. At the limiting state $V$, $h$ vanishes on the overlap and the two missing squares. Hence $h(V)=o(e^2)$ in signed integral notation. The contribution of $g$ on the missing squares is retained in the difference of the two stops. Writing $f(S)$ for the integral of $f$ against the signed change at $S$, the resulting transverse cost is at least
$$
 2\phi(V)+W(V)-W(U)-h(V)
 = 2b/3+W(V)-W(U)+o(e^2). \tag{3}
$$

To see the gain, $W$ vanishes on both rear survivors up to $O(e^2)$ errors, since $\rho<b$. The subtracted full face is the same. It suffices to compare $W$ on the two exterior rectangles. Put $K=\rho^2/2$. On a high edge at coordinate $p>2\rho$, integrated from 0 to any $q>2\rho$, $W$ integrates to $K$. At a low edge at zero, $h$ alone integrates to $2K$. Thus for $p,q$ near $a$,
$$
 \int_{[s,s+p]\times[t,t+q]} W
 \le \int_{[0,p]\times[0,q]} W
 =\int_{[0,a]^2} W+K(p+q-2a)
$$
for all sufficiently small nonnegative $s,t$. Indeed the derivatives in either shift are the high minus low edge integrals and stay strictly negative by continuity. The equality follows by varying the two lengths at zero shift. Now (2) gives $p+q\le 2a-\sqrt2 e+O(e^2)$ at $U$. The gain in (3) is therefore at least $\sqrt2 K e-O(e^2)$.

**Rate of approach.** In this contradiction argument also choose $e_n$ to tend to zero slowly enough that the absolute length excess over $1+2b/3$ is $o(e_n^2)$. This is possible at the same time as the earlier requirements, for example by taking the fourth root of the largest error including $1/n$. The gain just proved contradicts that choice, since axial cost is at least one.

Finally if the infimum defining $C_*$ equaled this endpoint, for each integer $k$ one could take a family within $1/k$ in limsup and then one increasing size with barrier error divided by $n$ at most $1/k$ and length ratio at most $1+2b/3+2/k$. Section 2 forces convergence along this sequence, contrary to §3. This proves strictness for the infimum itself.

The proof does not require a path of nested patches, connectivity, or bounds on the distances of outlying particles. Achieving the static transport cost ignores the changes in the available cross sections. Quantifying the least possible additional cost and matching it by admissible hops remain necessary for a determination of $C_*$.
