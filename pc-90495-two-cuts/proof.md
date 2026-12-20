# Rigid diode sheets with arbitrary charges and a sharp two-range bound

Denis Titov · Independent researcher · [PC-90495](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90495)

## 1. Result

Use the diode, units and initially empty gap of the question. The voltage is measurable in $[0,3/4]$. The cathode field stays nonnegative, including at all launches. No regularity of the launch schedule beyond local finiteness is assumed. Let $Q(t)$ be total charge injected by $t$.

**Theorem.** Every such train satisfies
$$
 \limsup_{t\to\infty}Q(t)/t\le (75/73)^{3/2}<1.04138. \tag{1}
$$
Let $N_m(t)$ count launches with $1/20<h_i<33/50$ through $t$. We also have the finite-time bound
$$
 Q(t)+\frac1{20}\sum_{s_i\le t,\ h_i\le1/20}h_i^3
 \ \le\ t+3+\frac{1001}{20000}N_m(t). \tag{2}
$$
Thus the sharp upper rate is one if $N_m(t)=o(t)$. In particular sheets of charges up to $0.05$ and sheets of charges at least $0.66$ may be interleaved in any order and at arbitrary times subject to admissibility. One is a supremum over this class.

This is a partial answer to the rigid case discussed by [Kang, p. 4](https://zenodo.org/records/24810603/files/child_main.pdf#page=4). We build on [Zhang and Cui's endpoint accounting](https://github.com/DelicateNorman/rigid-sheet-diode/blob/d1a252072ec1ee0c82a8bfcd69df4a02bfb632a5/proof.md) and our [earlier submission #4344](https://github.com/OpenRSI-Foundation/physics-commons/issues/4344). The latter gave $(250/231)^{3/2}<1.12588$ for unrestricted charges and the cubic correction when all charges are small. The new step is a simultaneous recursive comparison at both ends of a sheet. It captures the restriction that an earlier large sheet places on the field during the acceleration of later sheets. We combine it with the small-sheet comparison using a clock change confined to windows at intermediate sheets.

All decimal constants below are rational. [check.py](check.py) verifies strict inequalities on full parameter intervals and the small-cell convolution estimate.

## 2. A continuous majorant and two cuts

Work with a finite launch prefix ending at any chosen horizon. Write $U$ for the voltage ceiling, and $[a_i,b_i]$ for successive cumulative charge cells of length $h_i$, starting at 0. Extend to a locally finite ladder of endpoints in both directions by artificial cells of width $1/20$ outside the prefix. They cause no launches. Use
$$
 G(t)=U+\sum_{s_i\le t}h_i\min(x_i(t),1).
$$
Actual positions are used. We have $G\ge F+Q\ge Q$; $G$ is continuous since each launch adds a zero position. All accelerations are nonnegative and $h_i\le U$ from the field condition at launch. With $m_i=(a_i+b_i)/2$, the acceleration of sheet $i$ from launch is $6(F+Q-m_i)\le6(G-m_i)$.

For any nonnegative endpoint $c$, cap all sheets through $c$ at one and leave the others uncapped. Summing the midpoint accelerations gives
$$
 G(t)\le U+c+3\int_0^t(t-u)J_c(Q(u),G(u))\,du,\qquad
 J_c(q,z)=
 \begin{cases}2(q-c)(z-c)-(q-c)^2 & q>c,\\ 0&q\le c.\end{cases} \tag{3}
$$
This remains valid when the prefix through $c$ has not all launched. In particular $J_c\le(G-c)_+^2$. For both cuts $c=a,b$ at a cell $[a,b]$ the integrand is zero until the cell launches. This is also true for an artificial cell after the prefix.

## 3. A certified local bound

Write time as $T(y)$ for $y\ge2$, $T(2)=0$, with $T$ increasing and absolutely continuous. Suppose, up to the observation coordinate $y$,
$$
 g(v):=G(T(v))\le v+\epsilon .
$$
Take a cell $[a,b]$ containing $y-1$ and put $h=b-a$, $s=y+\epsilon-b$. Thus $1-h\le s\le1+\epsilon$. A launch of that cell must have coordinate at least $b-\epsilon$ since $G\ge Q$. Suppose $T'\le k$ on $[b-\epsilon,y]\cap[2,y]$ almost everywhere.

For $0\le p\le s$ put $X(p)=g(b-\epsilon+p)-b$ wherever defined. Then $X(p)\le p$. Introduce $W_0(p)=p$ and iterate
$$
 \begin{aligned}
 D_j(p)&=U+\min\left\{
 -h+3k^2\int_0^p(p-u)(W_{j-1}(u)+h)^2du,\ 
 3k^2\int_0^p(p-u)W_{j-1}(u)^2du\right\},\\
 W_j(p)&=\min(p,D_j(p)).
 \end{aligned} \tag{4}
$$
All $W_j\ge0$ since $h\le U$. Equation (3) at the two cuts gives $X(p)\le D_j(p)$ at every step. Indeed the physical-time weight is at most $k^2(p-u)$ after substitution, and we only extend nonnegative majorants across any initial missing time. A negative $X$ causes no problem because $(X+h)_+\le W_{j-1}+h$ and $X_+\le W_{j-1}$. In particular $g(y)\le b+D_4(s)$, using the **uncapped** bound at the last step.

The certificate gives $D_4(s)<s-\delta$ in each row, including interval boundaries.

| $U$ | $h$ | $\epsilon$ | $k$ | $\delta$ |
|---|---|---|---|---|
| $.73$ | $[0,.73]$ | $0$ | $1$ | $0$ |
| $.75$ | $[.66,.75]$ | $.001$ | $1.0003$ | $.00625$ |
| $.75$ | $[.05,.66]$ | $.001$ | $.9503$ | $.00625$ |

Here is a reproducible derivation of the discrete bounds. Cover $h$ by closed bins $[a',b']$ initially of width $.001$ and time by bins $[(j-1)/n,j/n]$, $n=1000$. Start the upper profile at the right endpoints. To bound either integral throughout time bin $j$, use its right endpoint, and for the input on bin $i\le j$ use the previous upper value there, adding $b'$ for the left cut. The integral of the kernel on bin $i$ is $(2(j-i)+1)/(2n^2)$. Use $-a'$ for the outside subtraction. Take the minimum, rounding the resulting bound upwards to a multiple of $10^{-9}$. Cap at $j/n$ on the first three passes only. Compare the last upper value with $(j-1)/n-\delta$ whenever $j/n\ge1-b'$. Bisect a charge bin and double $n$ if needed. In the program the weighted sums increase by twice the previous unweighted sum plus the new squared entry. The denominator uses $k$ in ten-thousandths. The [output](check.txt) shows that one refinement suffices.

For (1), rescale charge and field by $\alpha=73/75$ and time to $\tau=t/\sqrt{\alpha}$. This preserves the acceleration law and gives $U=.73$. Set $T(y)=y-2$ in scaled time. At a first contact $g(y)=y$, row one yields $g(y)<y$, impossible. Initially $g(2)=.73$. Hence $\alpha Q(t)\le t/\sqrt{\alpha}+2$ at any horizon, as claimed.

## 4. Localizing the loss to intermediate sheets

Return to unscaled units. Let $H=.05$ and call cells with $h_i\le H$ small. Only small cells (including the extensions) enter the following two sums. Define
$$
 e(v)=.1\sum_{\rm small} h_i^3 {\bf1}_{[0,.5)}(v-b_i),\qquad
 N(v)=\sum_{\rm small} h_i^3 n(v-b_i)
$$
where $0\le n\le1$ is supported in $[0,2.05)$ and specified below. Small endpoints in a window of length $w$ have total small charge at most $w+H$ by disjointness. Thus $e\le.000275$ and $N\le.00525$. Set
$$
 \mathcal I=\bigcup_{.05<h_i<.66}[b_i-.001,b_i+1],\qquad
 T(2)=0,\qquad T'=1+e-.05{\bf1}_{\mathcal I}.
$$
This clock is strictly increasing and unbounded. For $v-1$ in a small cell let
$$
 E(v)=1.53\,\mathrm{dist}(v-1,\{b_i\})^2,
$$
using the full endpoint ladder. Else put $E(v)=0$. Then $B(v)=v+E(v)$ is continuous, increasing with $.92<B'<1.08$ almost everywhere, and $0\le E<.001$.

Consider an interval from 2 on which $g\le B$. If $y-1$ belongs to a nonsmall cell, row two or three applies. For the intermediate row the entire comparison window lies in $\mathcal I$ wherever $T$ is needed. Consequently
$$
 g(y)<y+.001-.00625\le B(y)-N(y). \tag{5}
$$
We must also establish the bound by $W=B-N$ when $y-1$ lies in a small cell.

## 5. Small-cell comparison within a mixed ladder

This part adapts the reserve from [#4344, §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/ce0c687ccd871f23ff0cbaeb4f80152381b57698/pc-90495-rigid-sheets/proof.md). The following detail permits large gaps in the ladder.

Choose the nearer endpoint $c$ of the small cell containing $y-1$, so $|y-c-1|\le H/2$. At earlier $v$ let $q_0$ be the largest endpoint at most $B(v)$. As $Q\le g\le B$, majorize $J_c(Q,g)$ by
$$
 R_v(g)=\max_{0\le d\le(q_0-c)_+}\{2d(g-c)-d^2\}.
$$
The functions are nonnegative, nondecreasing and uniformly Lipschitz on compact ranges of the variables. At $W(v)$ we have, suppressing arguments,
$$
 R_v(W)\le (B-c)_+^2-2N(B-c-H-N/2)_+
 -{\bf1}_{\{B\ge c,\ B\ \mathrm{in\ a\ small\ cell}\}}(B-q_0)^2. \tag{6}
$$
At an endpoint use the cell on its right. In a small cell $R_v(B)=(B-c)_+^2-{\bf1}_{B\ge c}(B-q_0)^2$. At $B-u$ the maximizing $d$ is at least $(B-u-c-H)_+$. Integrate the derivative $2d$ over $0\le u\le N$ and use convexity of the positive part. **In a nonsmall cell** use instead $R_v(W)\le(B-c-N)_+^2$ and the same derivative bound for the unrestricted positive-part square. This avoids assuming that $B-q_0$ is small throughout the ladder.

For clarity, here are the estimates needed to integrate (6). Write $r=y-v$ and $K_m(r)=6r(m-r)_+$ for $r\ge0$, zero otherwise. Convolution below integrates the lag from 0 to infinity. We may extend the nonnegative majorant with clock weight $3(r+\int_v^y e)(1+e(v))$ to the entire past. This is an upper bound since the intermediate clock adjustment only reduces time increments. For weight $3r$ the estimates are as follows.

* Integrating the base square $(v-c)_+^2$ and adding $U+c$ gives $y+z^2(3/2+z+z^2/4)\le B(y)$, where $z=y-c-1$.
* Replacing $v$ by $B(v)$ costs at most $(K_{1.03}*E)(y)$ since $B(v)-c\le1.03-r$. The term containing $N$ saves at least $(K_{.92}*N)(y)$ by $1-H/2-H-.00525/2>.92$.
* For each small endpoint with $s=y-b_i\in[0,.925]$, $a_i\ge c$. Over $a_i\le B(v)<b_i$ we have $r\ge s$ and $dv/dB\ge1/1.08$. The last square in (6) saves at least $h_i^3 L(s)$ where $L(s)=s/1.08$ on this interval and zero elsewhere. These intervals are disjoint.
* The small-cell contribution of $E$ on $[1+a_i,1+b_i]$ has integral $1.53 h_i^3/12$. Its convolution cost is at most $h_i^3 P(s)$ with $P(s)=(1.53/12)\sup_{r\in[s-1,s-1+H]}K_{1.03}(r)$.

For the extra clock weight, use $R_v(W)\le(1.03-r)_+^2$ and reverse the order in the term with $\int_v^y e$. The coefficient at lag $p\ge0$ of $e(y-p)$ is at most
$$
 3p(1.03-p)_+^2+(1+.000275)(1.03-p)_+^3\le1.1{\bf1}_{[0,1.03]}(p).
$$
Thus each small cell costs at most $h_i^3 A(s)$ with $A(s)=.11|[0,.5]\cap[s-1.03,s]|$. Altogether the needed comparison follows from
$$
 n(s)+P(s)+A(s)\le L(s)+(K_{.92}*n)(s). \tag{7}
$$

The last part of [check.py](check.py) constructs $n$ successively on 205 half-open cells of width $.01$ from zero. On $[a,b)$ use the left value of $L-A$ if $b\le.5$, otherwise its lower bound from $a/1.08$ when $b\le.925$ or zero for $L$, less $.11(.5-(a-1.03)_+)_+$. Bound $P$ by the maximum of its kernel from $a-1$ to $b-1+H$ times $1.53/12$. A prior cell $j$ steps back adds at least its value times $.01$ times the smaller of $K_{.92}$ at $.01(j-1)$ and $.01(j+1)$ by concavity on the positive arc and zero elsewhere. Ignore the current cell's own nonnegative convolution. Take the smaller of the remaining budget and one, rounded down to a multiple of $10^{-6}$. All budgets pass and $n$ is strictly positive after its first cell through the rest of its support. Outside the support both costs vanish. This proves (7).

## 6. Closing the argument

On any interval with $g\le B$, (5) already gives $g<W$ in the nonsmall case. In the small case the estimates above give an upper bound by $W(y)$ for (3) evaluated with $R_v(W(v))$ in the clock variable. Hence $(g-W)_+(y)$ is bounded on each compact interval by a constant times its past integral, using the Lipschitz bound on $R_v$. This inequality holds in both cases. Gronwall gives $g\le W$ pointwise, even though $N$ need only be measurable. A first contact with $B$ is impossible in (5) and also in a small cell, since its endpoint then has $y-b_i\in[.95,1]$, giving $N(y)>0$. At a shared boundary either applicable case suffices. Initially $g(2)=.75<B(2)$.

Thus $Q(T(y))\le y+.001$. Each launched small endpoint in $[2,y-.5]$ adds $h_i^3/20$ to $T(y)$. The other launched small endpoints have total cubed charge at most $H^2(2+.501+H)$ by their disjoint intervals. The union of clock reductions has length at most $1.001N_m(t)$ because we truncated at horizon $t=T(y)$ and used only small artificial cells. Combining these bounds yields (2).

For sharpness take $0<c<1$, equal charges $h\le\min(.05,.75(1-c^{2/3}))$, and launch at $ih/c$ for integers $i\ge1$. Prescribe $F+Q=ct$ and integrate the acceleration. At $y=ct$ the positions are $((y-ih)^3+1.5h(y-ih)^2)/c^2$ after launch. Set $V=y-\sum_i h\min(1,x_i)$ over launched cells. This is nonnegative and $F=y-Q\ge0$. The sum dominates the right-endpoint sum for the decreasing function $\min(1,(y-m)_+^3/c^2)$ on $m\ge0$, which falls short of its integral by at most $h$. Subtracting the integral from $y$ gives at most $3c^{2/3}/4$. Thus $V\le.75$ and the rates tend to one as in Zhang and Cui's construction.

Unrestricted trains with a positive upper density of intermediate charges remain open here. In particular, the interval certificate at the unit clock and full voltage cannot simply be extended over that entire range.
