# An entropy bound for the classical Hénon trapping domain using weighted arc lengths

**PC-90592 · Denis Titov · Independent researcher**

Let $F(x,y)=(1.4+0.3y-x^2,x)$, $b=0.3$. Let $S$ have clockwise vertices
$(-931/500,49/25),(231/125,931/1500),(1743/1000,-49/75),(-371/250,-7/3)$,
and $\Lambda=\bigcap_{j\ge0} F^j S$. All terminating decimals below are exact. Logarithms are natural.

**Claim.** $h_{\rm top}(F|_\Lambda)<653941/1000000$. The change of coordinates $(x,y)\mapsto(1.4x,1.4y/0.3)$ gives the claim for $H(x,y)=(1-1.4x^2+y,0.3x)$. This addresses the strict first target of [PC-90592](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90592). No assertion of optimality, improved lower bound or subsequent milestone is made.

We control lengths by two different weights on the same arc. The first penalizes time away from the expanding fixed point in a derivative bound. The second controls how much of an arc can actually realize large expansion while spending most of its time nearby. Finally we count cuts of the trapping domain at an arbitrary spatial resolution. The finite graph below only verifies a derivative inequality.

## 1. A weighted derivative estimate

Put $J=[0.70,1.08]$, $\beta(x)={\bf1}_{x\notin J}$, $Q(x)=x^2+0.7x-1.4$, $k=0.389694$, $\ell=0.654271$, $\delta=0.025$. For $F^j p=(x_j,x_{j-1})$ write $B_n(p)=\sum_{j=0}^{n-1}\beta(x_j)$. We prove with an absolute constant $C$
$$
 \|DF^n(p)\|\exp(\delta B_n(p))\le C\exp(\ell n)\qquad(p\in S). \tag{1}
$$
The auxiliary scalar $Q(x_j)=x_j-x_{j+1}+b(x_{j-1}-x_j)$ has bounded partial sums. Set $r(x)=\ell+k Q(x)-\delta\beta(x)$.

The diagonal similarity with entries $1,\sqrt b$ makes $DF$ the symmetric matrix
$$
 A(x)=\begin{pmatrix}-2x&\sqrt b\\\sqrt b&0\end{pmatrix}.
$$
For $x\ge0$, $\log\|A(x)\|=\log(x+\sqrt{x^2+b})\le r(x)$. Indeed the log minus $kQ$ is strictly concave, with derivative $(x^2+b)^{-1/2}-k(2x+0.7)$. Its maximizer lies between $0.883896$ and $0.883897$. At the left endpoint its derivative is below $0.001$ and the value below $\ell-10^{-9}$. At both ends of $J$ its value is below $\ell-\delta$. These are rational checks after exponentiating with lower Taylor sums in [verify.py](verify.py).

**Three-step test.** Use closed intervals $I_i=[i/N,(i+1)/N]$, $N=512$. The graph node $(i,j)$ represents $(x_t,x_{t-1})\in I_i\times I_j$. An edge to $(z,i)$ covers the case $x_{t+1}\in I_z$. The program establishes a bounded integer function $P$ on the retained nodes such that, for every such triple $(y,x,v)\in I_j\times I_i\times I_z$,
$$
 \log\|A(v)A(x)A(y)\|-\big(r(y)+r(x)+r(v)\big)
 \le 10^{-6}\big(P(i,j)-P(z,i)\big). \tag{2}
$$

Here are precise verification details.

* For every clockwise side $p,q$, the function $(X_1-p_1)(q_2-p_2)-(X_2-p_2)(q_1-p_1)$ is nonnegative on $S$. Its composition with $F$ attains its minimum on the boundary since $DF$ is nonsingular. Checking four quadratic restrictions for each side gives strict positivity. Thus $F(S)\subset S$. Every $x_t$ for $t\ge0$ lies in $[-1.862,1.848]$. Both coordinates cannot be below $-1.56$ together, by the last side, whose two coefficients are positive.
* Keep intervals meeting the stated horizontal range. Drop pairs for which both upper ends are strictly below $-1.56$. The possible successors meet $1.4+bI_j-I_i^2$. For scaled lower and upper endpoints $l,h$ of this image (scaled by $N$), use $\lceil l\rceil-1\le z\le\lfloor h\rfloor$. Integer division in the code includes exact grid contacts. The first incoming set encloses all images obtained with the previous coordinate in the entire index range. Subsequent pruning retains destinations of edges between retained nodes. Starting at time 1 both coordinates are in range. Induction puts every orbit from $S$ in the final node set after at most 62 steps, forever. The bound is uniform and does not require convergence of pruning.
* The product in (2) is affine separately in each variable, so its norm is bounded above by the largest vertex Frobenius norm. Its entries in row order are $-8vxy-2b(v+y),\sqrt b(4vx+b),\sqrt b(4xy+b),-2bx$. The function frob returns its squared Frobenius norm times $D=1000N^6$ on grid vertices. The increasing integer table bounds $D\exp(2t/10000)$ from below for $-20000\le t\le50000$. It starts using $\exp(-4)>0.0183156388887$ and advances by the degree-three lower Taylor sum for $\exp(1/5000)$, rounding down. The first entry at least the vertex maximum gives a log upper bound $100t$ in millionths. The program fails if no such entry exists.
* The integer reward rounds down a lower bound for $10^6 r$ on a cell, using $Q(x)=(x+0.35)^2-1.5225$ and charging the full penalty unless the cell lies inside $J$. Subtract the three rewards from $100t$. When all three cells are nonnegative we may cap this edge weight at zero by the one-step result for the actual coordinates. Starting with zero, iterate $P_{\rm new}(s)=\max(0,\max_{s\to t}(w_{st}+P(t)))$. Check $P(s)-P(t)\ge w_{st}$ on **every edge**. The certificate has 35,036 nodes and 106,494 edges, with maximum potential 2,598,742. No estimate is inferred from a finite number of iterations alone.

To use (2), split a long product into consecutive disjoint triples, with at most two leftover factors at the ends in addition to a fixed initial prefix. Do this for each of the three offsets. By submultiplicativity each bounds the log of the same full product. Add the three inequalities. The potentials now telescope because the three sets of central times together cover every consecutive interior time once. Choose one consistent cell at each grid contact throughout. The rewards sum to three copies of $\sum r(x_t)$ up to a bounded endpoint term. Divide by three, telescope $Q$ and undo the fixed similarity. This proves (1).

## 2. A uniform cost for a positive run

A chart is a $C^2$ parametrized arc on $[0,1]$ whose two coordinate derivatives of orders 1 and 2 are all at most one in absolute value. Subsets of its parameter interval may be retained. We count charts with multiplicity in their parameter, so that the resulting bounds control integrals of speed.

One unrestricted step on the retained points in $S$ costs at most five charts. On an incoming interval trimmed to the hull of its retained parameters the first coordinate has absolute value at most $1.862+1=2.862$ by the speed bound. More precisely, on any interval of length at most $1/5$ meeting the retained set, its absolute value is at most $1.862+1/5$. The first coordinate after one step has first derivative at most $2(1.862+1/5)+0.3<5$ and second derivative at most $2+2(1.862+1/5)+0.3<25$. Split into five equal intervals and rescale. Discard empty intervals.

We next prove that $m\ge1$ successive steps with $x_0,\dots,x_{m-1}\in J$ and final $|x_m|\le2$ cost at most
$$
 C_0(\sqrt{2.4})^m,\qquad C_0=16448. \tag{3}
$$

Extend the function $x^2$ on $J$ to $g\in C^2(\mathbb R)$ with $1.39\le g'\le2.17$, $|g''|\le2$. For example continue $g''=2$ by linearly tapering it to zero over length $0.01$ at each end and set it to zero farther out. Use the extended recurrence $x_{j+1}=1.4+b x_{j-1}-g(x_j)$ everywhere on the chart. On retained parameters this also gives the correct first derivatives of the original iterates.

**The two-endpoint problem.** Given $Y=x_{-1}, X=x_m$, solve for $x_0,\ldots,x_{m-1}$. Applying $g^{-1}$ to $1.4+b x_{j-1}-x_{j+1}$ is a contraction on the internal vector in the maximum norm, with constant $1.3/1.39$. Thus the solution is global and $C^2$ by the implicit function theorem. Write $G(Y,X)=x_0$, $T(Y,X)=x_{m-1}$.

For either endpoint derivative the internal vector has maximum norm at most 1 by the differentiated recurrence at its largest entry. Its sum of absolute values is at most $1.3/(1.39-1.3)$ by summing the inequalities. Each second partial is at most $2/(1.39-1.3)<23$ in absolute value by the same maximum argument with source $g''$ times the first partials.

For fixed $Y$, the derivative of $X$ in the initial $x_0$ has sign $(-1)^m$ and magnitude $\prod_{j=0}^{m-1} k_j$, where
$$
 k_0=g'(x_0),\qquad k_j=g'(x_j)+b/k_{j-1}.
$$
This follows by taking consecutive ratios in the linearized recurrence. Thus $1.39\le k_j<2.4$ and $|G_X|\ge w=2.4^{-m}$. For either endpoint partial $\partial$, the inequality
$|\partial k_j|\le 2|\partial x_j|+(b/1.39^2)|\partial k_{j-1}|$
(with the last term omitted at zero) yields
$$
 |\partial\log|G_X||\le
 \frac{2\cdot1.3}{(1.39-1.3)1.39(1-b/1.39^2)}<25. \tag{4}
$$

**Chart subdivision.** For a unit incoming chart $(a(s),Y(s))$, let $X(s)$ be the terminal coordinate of the extended recurrence. Differentiate $a=G(Y,X)$ twice. The pure $s$ terms after division by $|G_X|$ cost at most $25/w$. The mixed and quadratic terms cost at most $50|X'|+25|X'|^2$ by (4). Consequently
$$
 |X''|\le 50(w^{-1}+|X'|^2),\qquad
 |(\arctan(\sqrt w X'))'|\le50/\sqrt w.
$$
Use $\lceil256/\sqrt w\rceil$ equal cells. The angle oscillation on a cell is less than $1/5<\arctan 2-\arctan 1$.

* If some point has $|X'|\le1/\sqrt w$, then throughout the cell $|X'|\le2/\sqrt w$ and $|X''|\le250/w$. The other output coordinate $T(Y,X)$ has derivatives bounded by $3/\sqrt w$ and $(1+250+23\cdot9)/w$. Affine rescaling gives one chart.
* Otherwise $X$ is strictly monotone. Parameterize by $X$ on the portion with $|X|\le2$. The inverse satisfies $|s_X|\le\sqrt w$, $|s_{XX}|\le100\sqrt w$. Now $Y(s(X))$ has first derivative at most 1 and second at most 101, so $T$ has bounds 2 and $101+23\cdot4<256$. Subdivide the terminal interval into at most 64 parts of length at most $1/16$ and rescale.

This proves (3), since $257\cdot64=16448$. Each change of parameter on a nondegenerate subinterval is one-to-one. Retain just the parameters originally required even when disconnected. Endpoints have zero length contribution. The speed integral on the retained set equals the sum after these changes of parameter by ordinary one-dimensional substitution. This also explains why the extended map outside a positive run imposes no condition on the actual dynamics.

## 3. Interpolation on each arc

For a chart $\gamma$ in $S$ set $v_n=|(F^n\circ\gamma)'|$, $B=B_n\circ\gamma$. From (1),
$\int v_n e^{\delta B}\le C_1e^{\ell n}$, uniformly in the chart. Fix a word of good and bad visits with $j$ bad steps. There are at most $j+1$ positive runs. Each final unit chart has length at most $\sqrt2$. Hence the integral of $v_n$ on that word is bounded by
$\sqrt2\, C_0^{j+1}5^j(\sqrt{2.4})^{n-j}$. Summing with a second weight gives
$$
 \int v_n e^{-599\delta B}\le\sqrt2 C_0
 \left(\sqrt{2.4}+5 C_0e^{-599\delta}\right)^n
 \le \sqrt2 C_0 e^{0.456 n}.
$$
Here $e^{14.975}>3000000$ and $1.55+82240/3000000<e^{0.456}$, checked by rational Taylor sums. Apply Hölder to the two weighted integrands with powers $599/600$ and $1/600$. The weights cancel pointwise. Every segment in $S$ is a union of a uniformly bounded number of charts. We obtain uniformly over such segments $I$
$$
 {\rm length}(F^n I)\le C_2 e^{c n},\qquad
 c=(599\ell+0.456)/600<0.653941. \tag{5}
$$

## 4. From lengths to separated sets

Fix any mesh $d>0$. At each of times $0,\ldots,n-1$ put a square grid in the plane with two independent uniform offsets modulo $d$, independent across times. Pull back all its horizontal and vertical lines meeting $S$ to time zero and restrict to $S$. Use also the four boundary edges. These are finitely many smooth cuts. Each full pullback is a proper embedded line since $F$ is a polynomial diffeomorphism. In generic position the restrictions are finite unions of arcs ending on the boundary.

Here are details justifying the count. A parametrized smooth arc of length $L$ has expected at most $2L/d$ intersections with an independent such grid, counting parameter preimages. Integrate the number of preimages of each coordinate over its levels and divide by $d$, using the one-dimensional change-of-variables formula with multiplicity. Critical values have measure zero. Thus boundary contacts and contacts with previous cuts are almost surely transverse and finite, with no corner or triple contacts. For triple contacts at grid vertices condition on earlier arcs and use that their smooth images have planar area zero. Parallel coincident arcs have probability zero too.

The expected total of contacts with the boundary is bounded by summing (5) for the four edges over times. For $i<j$, push the time-$i$ cuts forward to time $i$. They lie in the $O_d(1)$ grid segments clipped by the convex set $S$, by forward invariance. For an upper bound use each whole clipped segment. Condition on grid $i$ and apply (5) for $j-i$ and the grid estimate at time $j$. The expected pair count for these two times is at most $C_d e^{c(j-i)}$. Same-time intersections cost $O_d(1)$ since $F^i$ is injective. The expected total number of components of the cut complement is therefore at most $C'_d (n+1)^2 e^{cn}$. Indeed the number of arcs is bounded by the boundary contact count, and adding an arc with $r$ previous intersections adds at most $r+1$ regions. A proper embedded line cannot give an interior closed loop.

For any fixed finite $(n,2d)$-separated subset of $\Lambda$ in the Euclidean metric, almost surely no point lies on a cut. Also $\Lambda\subset\operatorname{int} S$ by strict trapping. Two points of one component have their iterates in the same squares throughout, at distances at most $\sqrt2 d$. Hence the set's cardinality is bounded by the expected component count. Take the upper exponential growth rate and then let $d$ decrease to zero. This proves $h_{\rm top}(F|_\Lambda)\le c$ and the claim. $\square$
