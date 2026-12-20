# A quantitative lower record law for the triangular Fermi–Ulam box

## 1. Result and scope

Use the initial data, collision rule and observations at minimum length in
[PC-90459, proposal 3596](https://github.com/OpenRSI-Foundation/physics-commons/issues/3596).
In fact fix any real $b>1$, set $T=b-1$, and let the length increase from 1 to $b$ at speed 1 and decrease back at speed 1. Write
$$E_N=1+\tfrac12\max_{0\le j\le N}|v(2jT)|^2.$$

**Theorem.** For almost every initial speed in $(0,2)$, for either initial direction and every initial position in $(0,1)$ whose trajectory avoids reversal impacts,
$$ E_N\ \ge\ c_b\left(\frac{\log N}{\log\log N}\right)^2 $$
for all sufficiently large $N$. The threshold can depend on the speed but is uniform in regular initial position. In particular at the golden ratio the almost sure lower limit of $\log E_N/\log\log N$ is at least 2.

This proves the lower direction of the proposed law. An upper limit at most 2 remains open here. The starting point is the [proposers' note, §§3–4 and 10–11](https://github.com/DelicateNorman/golden-ulam-records/blob/7679d8305af657e0566489ede46ac51ce9ff84bf/proof.md), which gives a lower bound of order $(\log\log N)^2$ at the golden ratio. We use their unfolding and finite-gap counting idea. The new estimate closes a closest pair, marks one-sided clearances and packs intervals of the velocity parameter using exact finite flights. This permits a geometric succession of scales for each fixed spatial bound.

## 2. Two sheets with fixed forward cuts

For completeness let $d=|v_0|/2$, $s=T(d-1/2)$, $J=(-T/2,T/2)$. Identify $(X,V)$ with $(-X,-V)$ in the symmetric interval, with physical position $|X|$ and physical speed $|V|$. Start at $X=\operatorname{sgn}(v_0)x_0$, $V=2d$. On a leg from length $l$ to $l'$ with slope $\rho=\pm1$ the end representative is
$$ (X+VT-2l'a,\ V-2\rho a),\qquad |X+VT-2l'a|<l'. $$
Indeed the free ray divided by the length is monotone or constant. On crossing odd integers the folded representative alternates sign, realizing reflection. The common final sign can be dropped. The velocity at minima is consequently $2(m+d)$ with $m$ integral. Keep this signed representative. Set $z=m+(X+1)/2$ at each minimum. If $n$ is the intermediate velocity index and $X_b$ the intermediate position, the two legs give
$$ u=m+(1-X)/2=s+(n+1/2)b-X_b/2,\quad
 z_{\rm next}=s+(n+1/2)b+X_b/2 .$$

Use the coordinate $x=z$ on the even sheet and $x=s-u$ on the odd sheet, indexing successive half-steps by time index, with the physical initial position used only in the initialization above. The map switches sheets and acts by
$$ f_{l,s}(x)=x+s-(2i+1)l,\quad il<x<(i+1)l,\quad
 l=1\ \text{on even},\quad l=b\ \text{on odd}. \tag{1} $$
The odd index in (1) is $-n-1$. The image of the indicated cell is $(s-(i+1)l,s-il)$. Thus forward cuts are fixed and inverse cuts are translates by $s$. Each regular step is injective. At even times the speed is $2|\lfloor x\rfloor+d|$. At fixed $s$ the excluded starts form a countable set by piecewise translation. Same-sheet repeats would give $ks+u+vb=0$ for integers $k>0,u,v$. Discard this countable parameter set.

## 3. Closing a long confined segment

Constants below can depend only on $b$. Let $R$ be a large integer. Suppose all even points through index $2N$ lie in $[-R,R]$. All intervening odd points are in $[-C_b R,C_b R]$ by (1). Take the following scales, with a sufficiently large fixed integer $A$ specified by the counting argument below:
$$ D=AR,\qquad \eta=R^{-6},\qquad H=\eta^D,\qquad
 N=N_R=H^{-10},\qquad \delta=2R/N . $$
Here $N_R$ is integral. In particular $\delta\ll\eta H$. Exclude parameters for which
$$ |ks+u+vb|\le\delta,\quad 1\le k\le K=\lceil B R/H\rceil,\qquad
 |u|,|v|\le B R k $$
for integers $k,u,v$ and a sufficiently large constant $B=B(b)$. This costs at most
$$ C_b\sum_{k\le K}R^2k^2\,\delta/k\le C_b R^2 K^2\delta=O_b(R^{-4}). $$
By (1) these bounds on the coefficients cover every confined flight of length $k$. The exclusions use no initial position.

Among the $N+1$ even points take a closest pair at times $a<c$. Its distance is at most $\delta$. Necessarily $P=c-a>K$. Take the list of $P$ points at indices $a,\ldots,c-1$ and use cyclic successors. Only the last step differs from the true image, by at most $\delta$. For each listed point $x_i$ assign the distance $g_i$ to the next point strictly on its right **on its own sheet**, capped at 1 and set to 1 when there is no such point. The open right intervals are pairwise disjoint on each sheet and $\sum g_i\le C_b R$.

Map this entire list by one true step. The odd list stays the same as a set. In the even list $x_a$ is replaced by $x_c$. No other even point lies between them by closest choice. The gap $\tilde g_i$ at the true image of $x_i$ in the image list therefore differs from $g_{i+1}$ (cyclic indexing) at only two possible indices, corresponding to the moved point and its left neighbor, and always by at most $\delta$.

If $\tilde g_i>g_i$, the open source gap contains a forward cut. Indeed the source neighbor exists at distance $g_i<1$ and would otherwise translate with $x_i$. If $\tilde g_i<g_i$, the open image gap contains an inverse cut by the identical argument for the inverse. Endpoints involved in these neighbor comparisons are regular. There are $O_b(R)$ cuts in the relevant intervals on the two sheets. By disjointness and the two possible changes from closing, only $O_b(R)$ consecutive pairs of cyclic gap lengths differ. Hence there are at most $1+C_bR$ distinct gap lengths.

Also mark $m_i=\min(g_i,d_i)$, where $d_i$ is distance to the next forward cut strictly on the right. Each new value requires a forward cut in a disjoint open gap. Fix $A$ so large that all the distinct values of both kinds number less than $D$. Some one of the $D$ bands
$$ (e,h)=(\eta^{j+1},\eta^j),\qquad 0\le j<D, $$
contains none of these values. Thus a gap is small ($\le e$) or large ($\ge h$). At a large gap the forward clearance $d_i$ is also either $\le e$ or $\ge h$.

## 4. Extracting a separated flight

There is a large gap at the rightmost point. There are at most $C_b R/h$ large gaps, fewer than $P$ by the choice of $B$. Use any maximal cyclic run of consecutive large gaps in **time order**. The entry point $y$ of this run follows a small gap. The preceding true image gap is at least $h-\delta$, so the preceding source gap contains a forward cut within $e$ on the right. Its branch maps that right endpoint to an inverse cut. Thus $|y-(s+p)|\le e+\delta$ for a lattice value $p$ on the incoming map, including a possible closing error.

At the last point of the run the true image gap is at most $e+\delta$. It contains an inverse cut. By (1) the first inverse cut on the right of the true image is exactly as far away as the first forward cut on the right of its source. Hence this source clearance is at most $e+\delta<h$, and therefore at most $e$ by the marks. Stop at the **first** point of the run with clearance at most $e$. Denote its next right forward cut by $q$ and the number of steps from entry by $k$, possibly zero.

All $k+1$ listed points from entry through stop have large gaps, so points on a common sheet are mutually at distance at least $h$. All steps before the stop have right clearance at least $h$. There is at most one closing error. Replace the initial point by the exact start
$$ y^*(s)=s+p+3e $$
on the entry sheet and take $k$ true steps. The initial change is between $2e-\delta$ and $4e+\delta$. Translation preserves it except for at most one error of magnitude $\delta$. Thus it stays positive and below $6e$, by induction using the right clearances. The new flight uses the same branches before the stop, and ends within $7e$ of $q$. No branch at the stop is required.

## 5. Packing the parameter intervals

Fix a band, the two sheets at entry and stop, and the lattice values $p,q$. For each possible $k$ and word of $k$ cells arising by the preceding construction, consider the set of parameters in $J$ realizing it. The endpoint of the exact flight on that word is affine of slope $k+1$ in $s$. Therefore each such set has outer measure at most $14e/(k+1)$, even if disconnected.

From each nonempty set take a representative $s_0$. Associate to it an interval
$$ \left[s_0,\ s_0+\frac{h}{16(k+1)}\right]. \tag{2} $$
These are comparison intervals. They need not cover the sets just measured. On (2) the exact flight continues on the same word, since at step $j<k$ its extra rightward motion is $(j+1)(s-s_0)\le h/16$, with clearance initially at least $h-6e$. Throughout this interval the endpoint is within $h/8$ of $q$ and every two same-sheet points up to and including the endpoint are more than $h/2$ apart. These estimates follow from the original separation and $6e+h/16<h/8$ for large $R$.

Two intervals for distinct words or lengths cannot overlap. At a common parameter the starts coincide, and the shorter path is a prefix of the longer one by determinism. If their lengths differ, two points of the longer path on the same sheet would both be within $h/8$ of $q$. Equal lengths determine identical words. This also handles the empty word. All intervals are in $J+[0,1]$. Summing the measure bounds by comparison with (2) therefore costs at most $C_b e/h$ for the fixed data. There are $O_b(R^2)$ choices of labeled cuts, because the list is confined and $s\in J$, and $D$ bands. The total is
$$ C_b R^2 D\eta=O_b(R^{-3}). $$
In particular the argument never sums separately over all flight lengths or all starting positions.

## 6. Passage to all observation times

The exceptional measures in §§3 and 5 are summable. By the first Borel–Cantelli lemma, for almost every $s$, for every large integer $R$, no regular orbit stays in the even box through period $N_R$. At an even exit $|\lfloor x\rfloor+d|\ge R-1$, so $E_{N_R}\ge 1+2(R-1)^2$. For $N_R\le N<N_{R+1}$, use monotonicity and $\log N_R=60 A R\log R$ to obtain the theorem. Passing from $s$ to initial velocities uses a nonsingular affine map on each sign. The countable exclusions on each line give the stated almost sure conclusion.

The closest-pair construction bounds how long an orbit can remain confined. An upper record bound would instead have to control early escapes. Neither the parameter exclusions nor recurrence give such a bound.
