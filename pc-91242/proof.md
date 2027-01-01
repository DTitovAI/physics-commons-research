# A two-root test for asymmetric ballistic annihilation

Denis Titov · PC-91242 · partial result

## 1. Result and prior steps

Use the atomless iid positive gaps and the independent iid velocities of [PC-91242](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094). Each collision removes both particles. Write $\epsilon=\min(\lambda,1-\lambda)$ for the minority share **among movers**. The equation $p=F(p)$, with the two arrival laws recomputed at $p$, has exactly one solution in $(0,1)$ in either range:

* $0<\epsilon\le 2/9$ at every positive speed ratio.
* $0<\epsilon\le 1/4$ when the minority moves at least as fast as the majority.

There is no moment or support restriction beyond the given positive atomless gap law. The other parameters remain open here. This is about the uniqueness prediction following Theorem 1, (5), of [Junge and Lyu](https://arxiv.org/pdf/1811.08378v10#page=4).

The root identities originate in the [note of Zhang and Cui](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md). See the secant approach of [Sun](https://github.com/DavetheSlayer/physics-commons-solutions/blob/7d4d431b3b55a870bbb544f624813c99affe56eb/pc-91242/proof.md), the distribution-free estimates of [Ma](https://github.com/yuema137/physics-commons-tasks/blob/df6ac9daa30f8535850b071cf3f4adbfbfb98390/results/pc-091242-arrival-scale/arrival-scale.md) and [Kuang](https://github.com/fykuang02/open-problem/blob/7ff66295e563633973161780f33f203cac5ab081/problems/PC-91242/README.md), and the stopped inspection argument of [Qian](https://github.com/QingyunQian/OpenProblemHunter/blob/adc981a8e77893433816d59d37031fe1ba429db7/problems/statistical/PC-091242-all-speeds-stopped-arrivals/submission/solution.md). The starting point here is [Xie's proof](https://github.com/zqxie77/physics-commons/blob/0588ebe65415b85f4a399a3c462776bc0eeec4c5/solutions/zqxie77/PC-91242/submission/proof.md) up to $1/5$ at every speed. Sections 2–4 below recall or adapt those arguments. The new estimates in §§5–8 keep the sign of the averaged race discrepancy, use the first gap in both parts of a signed test, and count velocity certificates independently of the gaps.

## 2. The arrival measures

Reflect and rescale time as needed so that $\lambda=1-\epsilon\ge3/4$. Denote the three velocity probabilities by $R=\lambda(1-p),p,L=\epsilon(1-p)$ at $+1,0,-v$. The extra case has $v\ge1$ in this orientation. Delete the origin particle. Let $X,Y$ be the original distances of the first particles reaching zero from the left and right respectively, with missing arrivals assigned infinity. Their finite laws are $g,f$ of masses $r,l$, respectively. They are independent, and finite arrivals are atomless because each distance is a finite gap sum on its defining event. The same reasoning conditioning on a gap excludes triple meetings. For two finite measures define
$$
 {\cal H}(g,f)(B)=\int {\bf1}_{vx<y}{\bf1}_{x+y\in B}\,g(dx)f(dy).
$$
Use multiplication for convolution and scalars for atoms at zero. Set $H={\cal H}(g,f)$, $K=gf-H$, $\alpha=|H|/(rl)$, with bars $|\cdot|$ denoting mass for positive measures. The required function is
$$
 F=\max\left\{(2\lambda-\alpha)/(2\lambda+2-2\alpha),\
 (2\epsilon-1+\alpha)/(2\epsilon+2\alpha)\right\}.
$$
The first branch is between $(1-2\epsilon)/(2-2\epsilon)\ge1/3$ and $\lambda/(1+\lambda)<1/2$, the second is at most $\epsilon/(1+\epsilon)$. Only the first branch can be active.

For the gap law $\mu$ and head-on pair measure $D$ the arrival identities are
$$
 f=\mu(L+pf^2+pH)+Df,\quad
 g=\mu(R+pg^2+pK)+Dg,\qquad
 D=\mu f(R-pH)=\mu g(L-pK). \tag{1}
$$
Here $D$ includes the approach gap from the boundary and the distance between endpoints of a head-on pair starting at site one. A successful exit at index $j$ can be tested on the prefix through $j$. Its extreme speed shields its route from the remaining sites, and it must be the only survivor of that prefix. In particular $j$ is odd. The next gap starts a fresh block. A head-on pair shields its interior in both orientations, giving the same measure $D$ by reading the configuration from the other endpoint.

For $f$, an immediate exit contributes $\mu L$. A stationary first site needs two successive left hits, the first absorbed and the second exiting. A head-on pair needs one further exit. If site one moves right and hits a stationary site, the attackers at that site must be this mover and the future exit, with the right mover winning. Viewed from the target, these are independent successful prefixes on opposite sides. Summing over their two lengths and including the external gap gives $\mu pH$. For the last identity in (1), delete the right mover at site one and require a first left arrival there. Insertion either hits that arrival head-on or consumes a stationary target. In the latter case deletion lets that target absorb the previously freed left attacker, so another fresh left exit is needed. This partitions $\mu R f$ into $D+\mu pH f$. The reflected partitions give the remaining equations. All products add actual distances, retaining dependence on index.

Set $A=L+pH$, $Q=R+pK$. Then
$$
 f=\mu[A+(1-A)f^2],\quad g=\mu[Q+(1-Q)g^2],
 \qquad C_f=\mu(1-A)f=D+p\mu f\ge p\mu f. \tag{2}
$$
Remove the independent first approach gap to write $f=\mu\bar f$, $g=\mu\bar g$. At each positive Laplace argument, using the same names for transforms, (2) gives
$$
 A=\frac f{1+f}+(1-\mu)\frac{\bar f}{1-f^2}
$$
and likewise for $Q,g$. Add and use $A+Q=1-p+pfg$ to obtain the measure identity
$$
 (1-f)(1-g)[1-p(1+f)(1+g)]=(1-\mu)(\bar f+\bar g). \tag{3}
$$
Cancellation of $1-fg$ is legitimate at positive argument, then uniqueness of Laplace transforms applies.

## 3. Roots and their existence

Taking transforms down to zero gives $p(1+l)(1+r)\le1$, $|A|\ge l/(1+l)$, $|Q|\ge r/(1+r)$, with equality for each individual arrival mass below one. The product bound is equality if both are below one. Throughout the first branch's range $2p(1+r)>1$ since $r>R$ (a stationary site followed by two right movers suffices for an additional exit) and $2p(1+\lambda(1-p))\ge1$. Hence $l<1$.

For clarity, all four masses $r,l,|H|,|K|$ are lower semicontinuous by finite prefix approximation. At product equality this forces continuity of $r,l$ by the product bound. At strict inequality one has $r=1$ and
$$
 |Q|=1/(1+l)-p(1-l)>1/2 .
$$
This strict bound persists locally, forcing $r=1$ there. The right side is strictly decreasing in $l$ throughout $2p(1+l)\le1$ for this range of $p$. Lower semicontinuity of $|Q|$ thus precludes any larger limit of $l$. Now $|H|+|K|=rl$ gives continuity of both, so the intermediate value theorem gives a root.

At a root $(2-\alpha)(R-p)-\alpha L=0$. If $r<1$, (3) and the mass identities give $R=pr(1+\alpha l)$, $L=pl(1+(1-\alpha)r)$. The left side would be $p(r-1)(2-\alpha+\alpha l)<0$. Thus $r=1$. Substitution of $L=l/(1+l)-p\alpha l$ now gives $[2-\alpha(1+l)] (1/(1+l)-2p)=0$. Consequently
$$
 p=\frac1{2(1+l)},\quad |A|=1-2p,\quad
 |H|=2l-\epsilon(1+2l),\quad |K|=\epsilon(1+2l)-l,\quad
 l\le\frac{\epsilon}{1-2\epsilon}. \tag{4}
$$

## 4. Cost of comparing two roots

Suppose $p_1<p_2$ are roots, write $\Delta=p_2-p_1$, $a=l_1>b=l_2>0$, $\delta g=g_1-g_2$ and similarly for other measures. Write $G_i$ for the cumulative distribution of $X$ at root $i$. We use
$$
 p_1\sup_x |G_1(x)-G_2(x)|\le c\Delta,\qquad
 c=\sqrt{\frac{2(1+a)}{(1-a)(1+2a)}}. \tag{5}
$$
Indeed at a root let $I$ be the arrival index from the left, $S_j$ the first $j$ gaps summed from the origin, $S_0=0$, and $U(B)=\sum_{j\ge1}\Pr(I\ge j,S_{j-1}\in B)$. Independence of the next gap gives $U(1-\mu)=1-g$ by telescoping. From (3) and (4),
$$
 U(1-g)+2pU(1+g)(l-f)=2(\bar f+\bar g)\sum_{n\ge0} f^n.
$$
One can cancel at positive Laplace arguments where all transforms are finite by geometric domination. The second term has nonnegative cumulative mass. Thus $U([0,t])\Pr(X>t)\le 2(1+l)/(1-l)$.

Stop inspection at $I\wedge\min\{j:S_j>t\}$. The outcome $X>t$ is known then and the mean number of steps equals $U([0,t])$. Order the two roots $i,j$ by decreasing $P_i=\Pr_i(X>t)$. Bernoulli relative entropy satisfies
$$
 (P_i-P_j)^2/(2P_i)\le d(P_i\Vert P_j)
 \le U_i([0,t])d(p_i\Vert p_j)
 \le U_i([0,t])\Delta^2/(2p_1(1-p_1)).
$$
For zero $P_i$ the comparison is immediate. The middle inequality follows by grouping stopped records according to the event. Expected log likelihood accumulates the same single-step divergence at each inspected step since the gap and conditional direction laws do not change. The outer inequalities follow from curvature in the first argument and limits. This proves (5).

Define $C=C_{f_1}+C_{f_2}$. The exact secant of (2) yields
$$
 \delta f=C\delta f+\mu(1-f_1 f_2)\delta A,\qquad
 p_1\delta f=B\delta A,\quad B=p_1\mu(1-f_1f_2)\sum_{j\ge0} C^j .
$$
Here $|C|=a/(1+a)+b/(1+b)<1$ and $B$ has signed mass $k=(1+b)/2$. Write $u_i=f_i-L_i\mu$. Since $p_i\ge L_j$, $C\ge L_2\mu f_1+L_1\mu f_2\ge f_1 f_2-u_1u_2$. Therefore $B=B_+-B_-$ with
$$
 B_-=p_1\mu u_1u_2\sum C^j,\quad
 B_+=p_1\mu[1+(C-f_1 f_2+u_1u_2)\sum C^j],\qquad
 |B_-|=d=\frac{(1+b)(a-L_1)(b-L_2)}{2(1-ab)} .
$$
Crucially **both** positive parts have a fresh factor $\mu$. Put $m=k+2d$. The bounds below will certify $m<1$ and $n=(1/(1-m)-1/(1-k))/2<1$ on the candidate root domains, using an independent preliminary restriction from §7 in the faster case.
## 5. Positive and negative parts at the first gap

Subtract $A=L+pH$ in the order
$$
 \delta A=\Delta(\epsilon-H_2)+p_1{\cal H}(\delta g,f_2)
                    +{\cal H}(g_1,B\delta A). \tag{6}
$$
The last operator has adjoint $P=P_+-P_-$ where
$$
 P_\pm q(y)=\int {\bf1}_{vx<y+s}\,q(x+y+s)\,g_1(dx) B_\pm(ds).
$$
Each preserves nonnegative nondecreasing functions. In $\sum_{j\ge0}P^j{\bf1}$ group words with even and odd numbers of minus letters to get $w=w_+-w_-$, the difference of nonnegative nondecreasing functions. The sum $S=w_++w_-$ uses the operator $P_++P_-$. The series converge absolutely in sup norm since $m<1$. At infinity the cutoff disappears, hence
$$
 T=S(\infty)=\frac1{1-m},\qquad W=w(\infty)=\frac1{1-k},\qquad
 n=w_-(\infty)=(T-W)/2 .
$$
In particular $w\ge1-n>0$.

Let $g_0=\max(0,1-|K_1|/L_1)$. The first site alone gives
$$
 \int G_1(s/v)\,\mu(ds)\ge g_0
$$
by $f_1\ge L_1\mu$. Each $B_\pm$ integrates this same increasing function to at least $g_0|B_\pm|$ by its independent first factor. Consequently each word of length $j$ at zero is at least $g_0^j$ times its mass at infinity. Indeed one can bound the remaining word by its value at zero and apply induction. Summing the odd words gives
$$
 w_-(\infty)-w_-(0)\le N_0
 = n-\tfrac12\left(\frac1{1-mg_0}-\frac1{1-kg_0}\right).
$$
Thus $w(0)\le W+N_0$ and $w(y)\ge w(0)-N_0$ for all $y\ge0$.

Put $h=|H_2|$, $R_* = b^{-1}\int G_1(y/v) f_2(dy)$. By the first gap of $f_2$, $R_*\ge g_0$. Also
$$
 S(y)\ge 1+mG_1(y/v)S(y),\qquad
 b^{-1}\int S\,df_2\ge Z=(1-m R_*)^{-1}.
$$
The first follows by restricting to $vx<y$, the second by Jensen. Since
$|W-w(y)|\le T-S(y)$, averaging over $H_2$ gives for $h>0$
$$
 h^{-1}\int w\,dH_2\ge W-T+Z .
$$
Indeed $S(x+y)\ge S(y)$, and $S(y),G_2(y/v)$ have nonnegative covariance under $f_2/b$. Combining this with the lower bound $w(0)-N_0$ gives
$$
 \epsilon w(0)-\int w\,dH_2
 \le \epsilon N_0+(\epsilon-h)W+(h-\epsilon)_+(T-Z). \tag{7}
$$
For $\epsilon\ge h$ use $w(0)\le W+N_0$ on the difference. For $h>\epsilon$ pair $\epsilon$ units of mass with $w(0)$ and apply the averaged bound to the remaining mass.

## 6. Keep the sign at the moving endpoint

For fixed $y$, write $t=y/v$, $w_t=w(y+t)$, $S_t=S(y+t)$ and $d_t=p_1(G_1(t)-G_2(t))/\Delta$. Integration by parts for the continuous cumulative discrepancy and (5) give
$$
 \frac{p_1}{\Delta}\int_{x<t}w(y+x)\,\delta g(dx)
 \le w_t d_t+c(S_t-S(y)).
$$
The variation of $w$ on this interval is at most the increase of $S$. Instead of estimating both endpoints independently use $w_t\le W+T-S_t$, $w_t\ge1-n$ and $c-d_t\ge0$. The right side is at most
$$
 c(W+T-S(y))-(1-n)(c-d_t).
$$
The average of $d_t$ under $f_2/b$ is $p_1(R_*-h/b)/\Delta$. Use two cases indexed by $j$. If this average is nonnegative, put $j=0$. Otherwise put $j=1$ and retain a subtraction of at least $(1-n)c$ after averaging. As $\Delta/p_1=(a-b)/(1+b)$,
$$
 R_*\ge r_j=\max\left(g_0,h/b-jc(a-b)/(1+b)\right).
$$
Test (6) against $w$, using $w-Pw={\bf1}$ and $\delta A([0,\infty))=2\Delta$. Substituting (7) and the last bound, a necessary condition for two roots is
$$
 \boxed{\quad 2\le
 \epsilon N_0+(\epsilon-h)W+(h-\epsilon)_+D_j
 + cb[W+D_j-j(1-n)] ,\quad
 D_j=T-\frac1{1-m r_j} .\quad} \tag{8}
$$
Either the mean acceptance is at least $h/b$, or one retains an endpoint saving of at least $cb(1-n)$. This sign constraint is useful even for arbitrarily close roots.

## 7. A preliminary restriction if $v\ge1$

Work at a single root. From the sequence of velocities on the left alone define $J$ as the first odd index with a right mover, except that index three is disallowed if the first two particles (numbered outward) are not approaching. The actual first index satisfies $I\ge J$ almost surely. Indeed a successful prefix must clear all earlier particles, so an exit from site three needs the first two to meet. At every $i\ge1$,
$$
 t_i=\Pr(J>2i-1)=(1-R)^i+
 {\bf1}_{i\ge2}R(p^2+pL+L^2)(1-R)^{i-2},
$$
with the second term absent at $i=1$. In the added event sites one and two have types stationary–stationary, stationary–left, or left–left, site three moves right, and the remaining tested odd sites do not. In particular $J$ is independent of the gap sequence. Independence of $I$ and the gaps is never assumed.

For $Y$ use the disjoint sufficient words of lengths $1,3,5$ given by zero, one or two repetitions of (non-left, left) followed by a left mover. Each adjacent pair annihilates regardless of gaps and the final left mover exits. Their probabilities are $L,(p+R)L^2,(p+R)^2L^3$. On the first event, conditional on $J$, the probability that the first opposite gap is less than the sum of $J$ independent gaps is at least $1-1/(J+1)$ by exchangeability of the largest gap. This ensures $Y<vX$. Its mean is bounded below by telescoping up through $t_{10}$. For the longer words, on $J\ge3$ or $J\ge5$ respectively, compare independent sums of the same length to get a lower bound of $1/2$ by atomlessness. Thus
$$
 \frac{|K|}{L}\ge
 \frac12+\sum_{i=1}^{10}\frac{t_i}{2i(i+1)}
 +\frac{(p+R)L}{2}t_1+\frac{(p+R)^2 L^2}{2}t_2. \tag{9}
$$
This uses $r=1$ from §3, so ignoring a missing majority hit has zero cost. No conditioning on a successful, gap-dependent length was used.

## 8. Rational certificate and scope

[check.py](check.py) excludes (8) for both signs by interval subdivision with rational endpoints. Run with Python 3.10 or later, assertions enabled. The [output](check.txt) gives an upper bound rounded up in millionths for each parameter strip. Here are details to audit the enclosures.

* Take $\epsilon\in[e,E]$. Start with $0<b\le a\le E/(1-2E)$ by (4). For $v\ge1$ in the extra strips, first exclude upper intervals of length $1/1000$ by (9). Its left side is $2+2a-2a(1+a)/(\epsilon(1+2a))$, decreasing in $a$ and increasing in $\epsilon$. On the right use the lower endpoints for each positive factor, with $p=1/(2+2a)$, $R=(1-\epsilon)(1-p)$, $L=\epsilon(1-p)$, and an upper bound for $R$ in $1-R$. Stop discarding at the first inconclusive cell, keeping its upper endpoint.
* In each box use lower endpoints for $g_0$ in $a$ and upper in $\epsilon$ by the same monotonicity. For $z=a,b$, the factor $z-L(z)$ is bounded above using the upper endpoint of $z$ and subtracting $\max(e(1+2z),z)/(2+2z)$ there. This uses (4) and monotonicity of both candidate differences. Thus $k,d,m,n$ have upper bounds, as does $N_0=\frac12\sum_{i\ge1}(m^i-k^i)(1-g_0^i)$ by monotonicity in $k,d$ and reverse monotonicity in $g_0$. The tests $m<1$, $n<1$ are made before (8).
* Use the upper endpoint of $a$ in $c$ and round the square root up. Use lower endpoints for $h,h/b$ in $b$ and upper in $\epsilon$, truncating below at zero. The difference $D_j$ increases in $m$ and decreases in $r_j$, so use the lower bound for $r_j$ including the appropriate sign. The possibly loose lower bound $W-D_j$ on the averaged test could have either sign. In (7) first use its positive part since $w>0$. Equivalently replace the first occurrence of $D_j$ in (8) by $\min(D_j,W)$. Those first three terms now increase weakly in $\epsilon$ and decrease weakly in $h$ at fixed remaining quantities. After substituting $E,h_{\rm low}$ one can enlarge this term back to $D_j$. When $E-h_{\rm low}$ is negative use the lower endpoint for $W$ in that product. Also $W+D_j-j(1-n)\ge0$.
* Bisect the wider coordinate when necessary, discarding only infeasible boxes by $b\le a$ or $2b\ge e(1+2b)$. There are 54 and 169 terminal boxes up to $11/50$ and from there to $2/9$. With the speed test, the three additional strips ending at $6/25,49/200,1/4$ have respective caps $0.264,0.272,0.281$ on $a$, and 4, 4, 12 terminal boxes. Every upper bound is below two. The small enumeration of velocity and gap words checks orientations separately and is not used to infer the infinite-system result.

This contradiction gives uniqueness. Reflection exchanges the two moving types and replaces $v$ by $1/v$, as required. For more balanced movers the signed sum need not be contractive under these estimates. No general uniqueness or counterexample is asserted.
