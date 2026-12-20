# A unit-rate theorem for unequal rigid sheets and a bound for unrestricted trains

Denis Titov · Independent researcher · PC-90495

## 1. Results

Use the conventions of [PC-90495](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90495), with peak voltage $3/4$, gap length one, sheet charges $h_i>0$ and cumulative injected charge $Q(t)$. Assume the cathode field is nonnegative, including at every launch. The voltage may be measurable. For finite or locally finite trains we prove the following bounds.

1. If every $h_i\le 1/20$, then
$$
 Q(t)+\frac1{20}\sum_{s_i\le t}h_i^3\le t+3. \tag{1}
$$
In particular the limiting upper rate is at most one, with no lower bound on the sizes and no condition on their ratios or their order. One is the sharp supremum for this class. If $\liminf_{t\to\infty}t^{-1}\sum_{s_i\le t}h_i^3>0$, the upper rate is strictly smaller.
2. For **all** sizes,
$$
 \limsup_{t\to\infty}\frac{Q(t)}{t}
 \le (250/231)^{3/2}<1.12588 . \tag{2}
$$
The conjectured one for all sizes remains open here.

[Kang, after Eq. (9)](https://zenodo.org/records/24810603/files/child_main.pdf#page=4) distinguishes the rigid problem from the cold-fluid result. We use the cumulative field, midpoint labels and capped trajectories in [Zhang and Cui, §§3–7](https://github.com/DelicateNorman/rigid-sheet-diode/blob/d1a252072ec1ee0c82a8bfcd69df4a02bfb632a5/proof.md). Their unrestricted factor is about $1.177031$. A straight comparison line at rate one can fail even with small sheets. For (1) we compare two different rounding costs integrated over each charge interval. For (2) we bound how early a large sheet can start, jointly with a field bound allowing short excursions.

## 2. Cumulative field and a cut at an endpoint

Work on any finite launch prefix and write $U$ for the voltage ceiling, initially $3/4$. Use endpoints $b_i=\sum_{j\le i}h_j$, $a_i=b_i-h_i$, and $m_i=(a_i+b_i)/2$. Set $G=F+Q$. Thus
$$
 G=V+\sum_{s_i\le t}h_i\min(1,x_i),\qquad
 x_i(t)=6\int_{s_i}^t(t-u)(G(u)-m_i)\,du .
$$
Raising $V$ to $U$ at fixed launches can only increase $G$. Indeed the positive part of the reversed difference is bounded on each compact interval by $6\sum_i h_i$ times its integral against $t-u$. Iteration gives a factorial denominator. The same Lipschitz estimate gives existence by successive approximation. The new train remains admissible, so $G\ge Q$, all positions and speeds are nonnegative, and each $h_i\le U$ by the field test at launch. At constant voltage $G$ is continuous, since a new position is zero.

Extend the list of endpoints to a locally finite ladder unbounded in both directions, including zero. Use artificial intervals of sizes within the same bound on each side. These intervals do not cause launches. For any nonnegative endpoint $c$, cap all charges through $c$ at one and leave the remaining positions uncapped. Write $q=Q(u)$. With
$$
 J_c(q,z)=
 \begin{cases}
 2(q-c)(z-c)-(q-c)^2 & q>c,\\
 0 & q\le c ,
 \end{cases}
$$
we obtain
$$
 G(t)\le U+c+3\int_0^t(t-u)J_c(Q(u),G(u))\,du . \tag{3}
$$
Indeed the sum of $h_i(G-m_i)$ over the launched cells beyond $c$ equals $\int_c^q(G-w)\,dw$ when $q>c$. A cell at its launch contributes zero to the integral. In particular one can use the prefix immediately before a launch to bound $G$ at that time.

## 3. A comparison clock for small charges

For this part put $H=1/20$, so all ladder spacings are at most $H$. Use the variable $y$ starting at 2, with physical time $T(y)$ given by
$$
 T(2)=0,\qquad T'(y)=1+e(y),\qquad
 e(v)=\tfrac1{10}\sum_i h_i^3{\bf1}_{[0,1/2)}(v-b_i).
$$
All sums over cells used in the comparison include the ladder extensions. If endpoints are in a window of length $w$, their cells have total length at most $w+H$. In particular $e\le e_* = H^2(1/2+H)/10$.

Let $\Lambda$ be the ladder. Use
$$
 E(v)=C\,{\rm dist}(v-1,\Lambda)^2,\quad C=1.53,\quad B(v)=v+E(v).
$$
All terminating decimals are exact. We have $E<.001$ and $0<1-CH\le B'\le1+CH\le1.08$ almost everywhere. Write $g(y)=G(T(y))$. Our aim is $g<B$.

For each $y\ge2$ choose a closest endpoint $c$ to $y-1$, so $|y-c-1|\le H/2$. In the variable $v$ of an earlier time, let $q_0(v)$ be the largest endpoint at most $B(v)$. As long as $g\le B$, the integrand $J_c$ is bounded above by
$$
 R_v(z)=\max_{0\le d\le(q_0(v)-c)_+}
        \{2d(z-c)-d^2\},\qquad z=g(v).
$$
Here $c$ is fixed for the current output $y$. This majorant is nonnegative, increasing in the weak sense and locally Lipschitz in $z$, uniformly on compact ranges of $v,y$. For any $N=N(v)\ge0$,
$$
\begin{aligned}
 R_v(B)&=(B-c)_+^2-{\bf1}_{B\ge c}(B-q_0)^2,\\
 R_v(B)-R_v(B-N)&\ge 2N(B-c-H-N/2)_+ .
\end{aligned} \tag{4}
$$
The first identity uses that $c$ is an endpoint. For the second, at $B-u$ the maximizing $d$ is at least $(B-c-H-u)_+$. Integrate the derivative $2d$ from $u=0$ to $N$ and use convexity of the positive part.

We construct $N(v)=\sum_i h_i^3 n(v-b_i)$, with $0\le n\le1$ supported on $[0,2.05)$. Hence $N\le H^2(2.05+H)=.00525$. Put $W=B-N$. We show that (3) with $R_v(W)$ on its right is bounded by $W(y)$.

## 4. Estimating the majorant

Write $r=y-v\ge0$, $K_a(r)=6r(a-r)_+$ for $r\ge0$, extended by zero to negative arguments. We use causal convolution $(K*f)(y)=\int_0^\infty K(r)f(y-r)\,dr$. Extend the integration in (3) to the entire past in the comparison coordinate, with weight
$$
 3\left(r+\int_v^y e(p)\,dp\right)(1+e(v)).
$$
The added integrand is nonnegative. First keep just the weight $3r$.

* The base term $U+c+3\int_{-\infty}^y r(v-c)_+^2\,dv$ is at most $B(y)$. For $z=y-c-1$ its excess over $y$ equals $z^2(3/2+z+z^2/4)\le E(y)$.
* Replacing $v$ by $B(v)$ in the square costs at most $(K_{1.03}*E)(y)$. Indeed the increase of the square is at most $2E(v)(B(v)-c)_+$ and $B(v)-c\le1.03-r$.
* The last line of (4) saves at least $(K_{.92}*N)(y)$, since $1-H/2-H-.00525/2>.92$.
* The squared remainder in (4) saves at least $\sum_i h_i^3 L(y-b_i)$, where $L(s)=s/1.08$ for $0\le s\le .925$ and zero otherwise. In this range $a_i\ge c$ and $B(y)\ge b_i$. Integrate over $a_i\le B(v)<b_i$ and change variables to $B(v)$. There $r\ge y-b_i$, the Jacobian is at least $1/1.08$, and the integral of the squared distance to $a_i$ over the cell is $h_i^3/3$. These source intervals are disjoint.

For the extra clock weight, bound $R_v(W)\le (1.03-r)_+^2$. At lag $p\ge0$ the coefficient of $e(y-p)$ is at most
$$
 3p(1.03-p)_+^2+(1+e_*)(1.03-p)_+^3
 \le 1.1\,{\bf1}_{[0,1.03]}(p).
$$
The second term results from reversing integration. For the last bound use $(M-p)^2(M+2p)\le M^3$ on $[0,M]$, with $M=1.03$. Thus each cell costs at most $h_i^3 A(s)$, where
$$
 s=y-b_i,\qquad A(s)=.11\,|[0,.5]\cap [s-1.03,s]|.
$$
Finally, $E$ on $[1+a_i,1+b_i]$ has integral $C h_i^3/12$. Its convolution cost per $h_i^3$ is at most
$$
 P(s)=\tfrac C{12}\sup_{r\in[s-1,s-1+H]}K_{1.03}(r).
$$
These estimates give the desired majorization if
$$
 n(s)+A(s)+P(s)\le L(s)+(K_{.92}*n)(s)\qquad(s\in\mathbb R). \tag{5}
$$

## 5. Exact construction and conclusion for small sheets

[check.py](check.py) constructs a step function on the 205 half-open intervals of width $.01$ starting at zero. For a cell $[a,b)$ it lower bounds $L-A$ by its value at $a$ if $b\le.5$. Otherwise use the lower bound $a/1.08$ for $L$ when $b\le.925$ and zero otherwise, and subtract $.11(.5-(a-1.03)_+)_+$. Upper bound $P$ by the maximum of the kernel from $a-1$ to $b-1+H$ times $C/12$. For each earlier cell $j$ steps back add its chosen value times $.01$ times the smaller value of $K_{.92}$ at $.01(j-1)$ and $.01(j+1)$. This lower bounds the earlier integral by concavity on the positive arc and zero outside. Ignore the current cell in that integral. Truncate the resulting budget above at one and round down to a multiple of $10^{-6}$. All budgets are nonnegative and every value after the first is positive. This proves (5) on the cells. Outside them both costs vanish and $n=0$.

If a first contact $g=B$ occurred, (3) and the majorization up through that time would give $g\le W$. In detail, $(g-W)_+$ is bounded on this compact interval by a constant times its past integral, using the uniform Lipschitz bound for $R_v$ and the bounded clock speed. Gronwall's inequality, or iteration, gives zero pointwise even for measurable $W$. But $N(y)>0$ everywhere, since a ladder of mesh at most $.05$ has an endpoint with $.1<y-b_i<.3$. This contradicts contact. Initially $g(2)=U<B(2)$, so the comparison holds throughout.

Thus $Q(T(y))\le y+.001$. Each endpoint in $[2,y-.5]$ contributes $h_i^3/20$ to the clock delay. The remaining launched endpoints lie below 2 or in $(y-.5,y+.001]$, of total cubed charge at most $H^2(2+.501+H)$ using disjointness for positive endpoints. This proves (1).

For sharpness, take any $0<c<1$ and equal charges $h\le\min(H,\tfrac34(1-c^{2/3}))$. Launch at $ih/c$ for $i\ge1$ and prescribe $G=ct$, as in the comparison construction of Zhang and Cui, §10. Put $y=ct$. Direct integration gives $x_i=((y-ih)^3+\tfrac32 h(y-ih)^2)/c^2$ after launch. Choose $V=y-\sum h\min(1,x_i)$. It is nonnegative and $G\ge Q$. The sum dominates the right-endpoint sum of the decreasing function $\min(1,(y-m)_+^3/c^2)$ on $m\ge0$, with mesh $h$. This sum falls short of the integral by at most $h$. Subtracting the integral from $y$ gives at most $3c^{2/3}/4$, so $V\le3/4$. The achieved rates tend to one.

## 6. A separate bound for unrestricted sizes

Scale charge and field by $\alpha=231/250$, time by $\tau=t/\sqrt\alpha$. This preserves the acceleration equation and gives $U=H=.693$ in scaled units. All sheet sizes in these units are at most $H$. In this section every charge, field and endpoint is scaled. Put $y=\tau+2$, $g(y)=G(\tau)$, and
$$
 A=.029,\qquad L=.47,\qquad \ell=.727,\qquad u=.800 .
$$
Use a pulse $E(y)=A$ on each **open** interval $b_i+(\ell,u)$ whose cell has $h_i\ge L$, and zero elsewhere. The intervals are disjoint. We prove together
$$
 g(y)<y+E(y),\qquad
 y_i\ge b_i-k(h_i),\qquad
 k(h)=\left(A-\tfrac14(h-A)_+^4\right)_+ ,                 \tag{6}
$$
where $y_i$ is the launch coordinate. We first give the estimates used for the induction.

### Two cuts

Choose the cell $[a,b]$ containing $y-1$, taking the one to the right in a tie. Write $h=b-a$, $s=y-b$, so $1-h\le s\le1$. Assume the field bound holds at earlier times, and earlier launches satisfy their bounds. If the selected cell has not yet launched, then $g\le H+a<y$. Otherwise it is among the earlier launches, since its endpoint is at most $y-(1-H)$. At the instant of any launch its new position is zero and we can always omit it when computing $g$.

For (3) the past integrand is at most $(v+E(v)-c)_+^2$, with $v$ the earlier coordinate. At the cut $c=b$, integrate over the whole past. The base value relative to $y$ is
$$
 f(s)=H-s+s^4/4 .
$$
At the cut $c=a$, the integrand is zero before the selected launch, hence before $v=b-k(h)$. Integrating just the base square on $[b,y]$ gives the relative value
$$
 H-s-h+3\int_0^s r(s+h-r)^2\,dr
 = f(s)+h(s^3+\tfrac32hs^2-1).
$$
The entire extra interval $[b-k(h),b]$, including any pulse there, costs at most $3(s+k(h))(h+A)^2 k(h)$. In both estimates a nonnegative integral can be extended to times before the actual initial time.

### Bounding the pulses

For $x=0$ at the right cut and $x=h$ at the left cut, set
$$
 \begin{aligned}
 p(h)&=1+{\bf1}_{h+L\le u+A},\qquad z=(s-\ell)_+,\\
 R(x)&= A\left[\tfrac32 p(h)(u-\ell)(s+x+A)^2
 +{\bf1}_{h\ge L}\,6\min(u-\ell,z)z(\ell+x+A)\right].
 \end{aligned}
$$
At lag $r=y-v$ a pulse increases the weighted square by at most $6Ar(s+x+A-r)_+$. The right cut needs only $v\ge b-A$, and for the left cut we only need pulse corrections on $[b,y]$. A later cell emitting a pulse has endpoint at least $b+L$ and $L+\ell>1$. Earlier pulse endpoints must be at distance at most $u+A$ to the left of $b$. The nearest is at least $h$ away and successive ones are separated by at least $L$, so there are at most $p(h)$ since $u+A<2L$. Use the maximum of the quadratic for each. For the selected cell's own pulse, the lag is at most $z$. On $[0,z]$ the quadratic increases since $s\le1<2\ell$. Multiplying its maximum by the available duration proves the bound $R(x)$.

Consequently $g-y$ is at most the smaller of
$$
 \begin{aligned}
 f(s)+R(0),\\
 f(s)+h(s^3+\tfrac32hs^2-1)+R(h)+3(s+k(h))(h+A)^2k(h).
 \end{aligned}                                                     \tag{7}
$$
This minimum is **strictly below** $A{\bf1}_{h\ge L,\ \ell<s<u}$, which is $E(y)$ since every pulse lies in its own cell shifted by one. Indeed $1-L<\ell<u<1$.

Here are the details of the finite inequality check in [check.py](check.py). Cover $0\le h\le H$, $1-H\le s\le1$ by rectangles, splitting initially at the pulse boundaries for $h\ge L$. For smaller $h$ use no own pulse, also testing the limiting value from below at $L$. For the large cells check both endpoints of the pulse at threshold zero. On each rectangle bound $f$ at the lower $s$ since $s\le1$, $p$ and $k$ at the lower $h$, and every remaining nonnegative increasing factor at its upper endpoint. For the signed term $h(s^3+1.5 h s^2-1)$ use the maximum over the two endpoint multipliers after replacing the bracket by its upper bound. Discard boxes with $\max(s)+\max(h)<1$. If neither bound is strict, bisect the longer edge. The rational check terminates at depth at most 13. The own-pulse expression evaluated at the upper endpoints is a bound since $z$ and $\ell+x+A$ are nondecreasing there.

### Why the start restriction is available

Suppose the current event is a possible early launch of a sheet $[d,e]$ with charge $w=e-d$, at $y<e-k(w)$. Then $y-1<d$ since $w<1$, so both selected cuts are at most $d$. Before launch $Q\le d$. For $v\ge d$ the integrand in (3) is at most
$$
 (v+E(v)-c)^2-(v+E(v)-d)^2 ,
$$
by increasing the endpoint variable to $d$ and the field to $v+E(v)$. Both integrals leading to (7) include the full interval $[d,y]$ when it is nonempty because $b\le d$. In any part before the initial time, the replacement upper bound is still nonnegative. We may therefore subtract $(y-d)_+^4/4$ from **both** bounds in (7). If the selected cell has not launched yet, the simpler estimate $g\le H+a<y<e$ already precludes the launch.

By the field test, $g(y)\ge e$ is necessary. The strict bound $g<y+E(y)$ first forces $y>e-A$. Using the subtraction then gives
$$
 e\le g(y)< y+A-\tfrac14(w-A)_+^4\le y+k(w),
$$
a contradiction. The launch restriction is thus proved using only **earlier** launch restrictions.

To formalize the induction on a finite interval, start at $y=2$ with $g=H$. Between launch times a first failure of the strict field inequality is impossible by (7). Such a first failure would exist if there were any, since $g$ is continuous and the pulse function on open intervals is lower semicontinuous. At each launch use the preceding prefix to establish the strict field bound there and the launch restriction as just shown. This proves (6). Thus the scaled cumulative charge is at most $\tau+2+A$. Undoing the scaling gives (2). Both proofs apply at every finite horizon by truncation. Neither argument assumes a uniform separation of launch times.
