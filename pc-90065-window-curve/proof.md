# The gain exponent at every memory length for the half-root class, and a positive plateau for every root

PC-90065, Denis Titov

## Claim and scope

We study the abstract two-coordinate positive linear system and the exact realized activity budget of [Liu, proposal 1013](https://github.com/OpenRSI-Foundation/physics-commons/issues/1013). The answer to the original least-coefficient question is **already listed** for [Ren Asagiri, 1080](https://github.com/OpenRSI-Foundation/physics-commons/issues/1080). Their stated result gives equality at and above the threshold and a strict exponent gap below. We ask a further question. What is the value of the exponent below the threshold? The focus here is a formula on that range, including existence of the limit. We make no priority claim about the threshold or its proof.

Let $E$ be a two-sided stationary irreducible finite continuous-time chain with generator $Q$. Let $r=g_1-g_0$ be the difference of the two diagonal growth rates. Let $\psi(\theta)$ be the principal eigenvalue of $Q+\theta\,\mathrm{diag}(r)$, with $\psi'(0)<0<\psi(1)$ and $\psi(\kappa)=0$ for $0<\kappa<1$. Write $K=\max|r|$, $v=\psi'(\kappa)>0$, $L=\log(1/a)$ and $w=cL$. Use any fixed cap $H>0$. Divide both coordinates by the baseline factor $\exp(\int_0^t g_0(E_s)\,ds)$ and call the resulting positive coordinates $P,F$. The two rates $u,j$ take values in $[0,H]$. Each is a deterministic measurable function of the relative-time environment path over the last $w$ units, including the current state, with no other information. We have
$$
 P'=-uP+jF,\qquad F'=rF+uP-jF,\qquad
 x=F/(P+F),\quad U=(1-x)u,\quad V=xj .
$$
The almost-sure limsup time average of $U+V$ is at most $a$. The supremum of the long-run log growth rates of $P+F$ under these rules is $\Delta_H(a,w)$. Define
$$
 \beta(c)=\lim_{a\downarrow0}\frac{\log\Delta_H(a,cL)}{\log a}
$$
when it exists. A smaller exponent means a larger gain on this scale.

**Theorem.** For every such instance:

1. If $\kappa=1/2$, the limit exists for every fixed $c\ge0$ and
$$
 \boxed{\displaystyle \beta(c)=\min\left\{\frac34,\
      \max_{1/2\le\theta\le1}\frac{2\theta-c\psi(\theta)}{1+\theta}\right\}.}       \tag{1}
$$
2. For every $0<\kappa<1$,
$$
 \boxed{\displaystyle 0\le cK\le (1-\kappa)^2\quad\Longrightarrow\quad
     \beta(c)=\kappa(2-\kappa).}                                                 \tag{2}
$$

In particular (2) extends the instantaneous and sublogarithmic baseline in [1013] to a nonzero interval of logarithmic coefficients. Its right endpoint need not be sharp. We leave the remaining intermediate lengths at general roots open. Formula (1) includes the earlier threshold $4/(3v)$ at the half root. The class is nonempty. For the two-state generator with both jump rates one and $r=(-2,1)$, $\kappa=1/2$, $v=2/5$ and the saturation threshold is $10/3$. At the intermediate length $c=20/11$ formula (1) gives **$8/11$**, strictly between $3/4$ and $2/3$. Indeed $\psi(\theta)=(\sqrt{4+9\theta^2}-2-\theta)/2$ and at $\theta=8/9$ its value and derivative are $2/9$ and $7/10$. This is the maximum point by the derivative test in Section 4.

## 1. Preliminary estimates

For $R_{s,t}=\int_s^t r(E_z)\,dz$ and any fixed $\theta$,
$$
 \mathbb E_i e^{\theta R_{0,t}}\le C_\theta e^{t\psi(\theta)}.
$$
Condition on a small first step to get the exponential of the tilted matrix applied to the vector of ones. Bound that vector above and below by multiples of its positive principal eigenvector $f_\theta$. The principal eigenvalue is simple and analytic by irreducibility. The long-time log moment gives convexity and hence $\psi(p)<0$ on $(0,\kappa)$ and $v>0$. Changing measure by the martingale
$$
 e^{\theta R_{0,t}-t\psi(\theta)}f_\theta(E_t)/f_\theta(E_0)
$$
gives a chain with off-diagonal rates $Q_{ij}f_\theta(j)/f_\theta(i)$. Uniformly in the starting state, a segment of fixed length coefficient $\alpha>0$ times $L$ has probability at least
$$
 \exp\{-\alpha(\theta\psi'(\theta)-\psi(\theta))L-o(L)\}
$$
of displacement within $L^{2/3}$ of $\alpha\psi'(\theta)L$. Indeed under the changed law exponential moments about this center are at most $C\exp(O(q^2)L)$ at arguments $\pm q$ by analyticity and the bounded eigenvector ratios. Take a sufficiently small constant times $L^{-1/3}$ and undo the change. A fixed number of successive such tests can be combined by conditioning.

For fixed budget and policy, the time-one linear maps form a stationary ergodic cocycle with nonnegative entries and uniformly bounded norms and inverse norms. The time-one shift of the chain is mixing. The subadditive ergodic theorem for the log of the product norm and comparison of a strictly positive vector with the maximal column sum give a deterministic growth rate $g$. Interpolation over bounded times is harmless and $|\log((P(t)+F(t))/(P(0)+F(0)))|\le Kt$.

Only for analysis put
$$
 M_t=\max_{0\le s\le t}P(s),\quad Y_t=F(t)/M_t,\quad
 B_t=\log(M_{t+1}/M_t),\quad J_t=\int_t^{t+1} j .
$$
The record increases only at $P=M$, giving almost everywhere
$$
 (\log M)'\le(1+Y)V,\qquad Y'\le(r+U)Y+U,\qquad Y'\le rY+H.
$$
Consequently, for $0<p_0<\kappa$, $\sup_t\mathbb E Y_t^{p_0}<\infty$ uniformly over rules. Integrate the last inequality, divide ages into unit intervals, bound drift variation by $K$ per unit and use subadditivity of the power with $\psi(p_0)<0$. Total growth on one unit gives
$$
 B_t\le K+\log(1+Y_t),\qquad
 B_t\le C(1+Y_t)\int_t^{t+1}V\le C(1+Y_t)J_t .                                   \tag{3}
$$

Sample an independent uniform integer $t$ in $[4m,N-1]$, $m=\lceil DL\rceil$ for a large fixed $D>c+4$. All expectations below include this index unless specified. For all sufficiently large $N$ depending on the rule and $a$,
$$
       g\le\mathbb E B_t+e^{-3L},\qquad
       \mathbb E\int_{t-4m}^{t+1}(U+V)\le C L e^{-L}.                              \tag{4}
$$
Telescope the record, use $P(N)+F(N)\le M_N(1+Y_N)$ and the uniform moment. For the cost use boundedness and reverse Fatou on the almost-sure limsup, counting overlaps. We take $N$ large before changing $a$.

At any integer $s=t-i$ with deterministic $0\le i\le 2m$, except with probability $O(Le^{-L})$, we have
$$
 Y_s\le W_s^*,\qquad
 \mathbb E (W_s^*)^\kappa\le \exp(-\kappa L+o(L)),                               \tag{5}
$$
where $W_s^*$ is measurable through $s$, including the sampled index. In fact discard $\int_{s-m}^s U>1$. For integer $n\in[s-m,s]$ integration gives
$$
 Y_s\le e\,e^{R_{n,s}}Y_n+
    e^{1+K}\sum_{i=n+1}^s e^{R_{i,s}} W_i,\qquad W_i=\int_{i-1}^i U.              \tag{6}
$$
For $n=s-m$ the old term exceeds $e^{-L}$ with probability $O(e^{-3L})$ by the $p_0$ moment and conditioning at $n$, if $-D\psi(p_0)>5+p_0$. Use $e^{-L}$ plus the sum for $W_s^*$. Condition at each $i$ and use $\psi(\kappa)=0$, Jensen on $W_i$ and (4). All constants may depend on the fixed instance. These estimates require no stationary law for the coordinates.

## 2. A converse criterion

Fix $0<h<1$ and $\kappa\le\theta\le1$. Define
$$
 T=\frac{c\psi(\theta)+(1-\theta)h}{\theta},\quad Z=h+T .
$$
Suppose $2h+T<2$. The following conditions suffice to rule out a sequence with $g\ge e^{-hL}$:
for every $b\in[1-h,h/\kappa-1]$,
$$
 \begin{split}
 D_b&=\min\{Kc,h/\kappa-1-b\}<1-h,\\
 0<\lambda&< b,\quad h+b-1<\kappa\lambda,\quad
 h+(1-\kappa)\lambda-b+T<1                                                       \tag{7}
 \end{split}
$$
for some $\lambda$ depending on $b$. If the interval is empty the conditions are vacuous.

### 2.1 A contributing time and its observed segment

Suppose such a sequence exists. Passing to a subsequence, there is an event of probability $e^{-dL+o(L)}$ on which
$$
 Y_t=e^{bL+o(L)},\qquad J_t=e^{-j_*L+o(L)},\qquad
 d+(j_*-b)_+\le h,\qquad 1-h\le b\le h/\kappa-1 .                              \tag{8}
$$
Here and below the sublinear errors in event bounds are deterministic and uniform on the events. To justify the selection, (3)–(4) make the contribution below $e^{(1-h)L-\sqrt L}$ negligible. Above $e^{B L}$ the first bound in (3) and the $p_0$ moment make it negligible for sufficiently large fixed $B$. On the remainder $B_t=O(L)$ and $J_t<e^{-(B+3)L}$ can be discarded. Bin both logarithms in intervals of width $\sqrt L$, take a bin contributing at least $e^{-hL}$ times an inverse polynomial, and extract limits for the two exponents and the probability cost. Equation (3) gives the first constraint in (8), and (5) gives $d\ge\kappa(1+b)$.

Put $l=\lceil cL\rceil$, $s=t-l-1$. The rate event depends only on the segment $[s+1,t+1]$. For any suffix of $[s,t]$, the probability of drift above $(Z+\epsilon)L$ is at most $C e^{-(h+\theta\epsilon)L}$, by the $\theta$ moment and $\psi(\theta)\ge0$. Check on an integer grid and interpolate with the bounded slope. Hence we may impose a cap $ZL+o(L)$ simultaneously on all such drifts. As usual impose any fixed positive tolerance first, then let it decrease slowly enough to preserve the exponent in (8).

For either charged flux $A'=U,V$, and any deterministic offset of $t$ used below, the expectation of
$$
 \int_s^{t+1} A'(u)e^{R_{u,t+1}}\mathbf1_{\{R_{u,t+1}\le ZL+o(L)\}}\,du
$$
is at most $e^{(T-1)L+o(L)}$. Condition on the sampled index and history up to $u$ and use
$$
 e^R\mathbf1_{\{R\le ZL+o(L)\}}\le e^{(1-\theta)ZL+o(L)}e^{\theta R},
 \qquad (1-\theta)Z+c\psi(\theta)=T,                                            \tag{9}
$$
then apply (4). Bounded changes of the cap and of the final time by one unit do not affect the exponent.

Since $h+T-1<1-h\le b$, the contribution of all new inputs on $[s,t]$ to the upper comparison for $Y_t$ is negligible on (8), in the following precise sense. Discard $\int_s^t U>1$ and the event that the propagated input integral in (9) for $U$ is above $e^{(b-\epsilon)L}$ for sufficiently small fixed $\epsilon>0$. Both have exponentially smaller probability than (8). The differential inequality for $Y$ now implies, simultaneously at every integer $i\in[s,t]$,
$$
                  e^{R_{i,t}}Y_i\ge e^{bL-o(L)}.                              \tag{10}
$$

Moreover every ordered drop in this segment satisfies
$$
       -R_{i,k}\le D_b L+o(L),\qquad s\le i\le k\le t+1.                         \tag{11}
$$
The bound $Kc$ is immediate up to constants. For integer $i\le k\le t$, remove the exceptions in (5) and use (10). If $-R_{i,k}\ge D'L$, then $W_i^* e^{R_{k,t}}\ge e^{(b+D')L-o(L)}$. Its $\kappa$ moment is at most $e^{-\kappa L+o(L)}$ by conditioning at $k$. A union over $O(L^2)$ pairs rules out any $D'>h/\kappa-1-b$. Interpolate and extend by one unit. This controls the worst intermediate decline, even if the final net drift is positive.

### 2.2 Lowering the required entrance level

Bin $R_{s+1,t}$ once more and retain a bin with the same probability exponent. Write $R_{s+1,t}=zL+o(L)$ there and $u_0=b-z$. Let $\Gamma$ be the event on $[s+1,t+1]$ specified only by this drift bin, the bin for $J_t$, the suffix caps and the ordered drop bound restricted to this segment. Along a subsequence its stationary probability is $e^{-I L+o(L)}$ with $I\le d$. For the gap of one unit the transition matrix is strictly positive. Thus, conditional on **any** past through $s$, the probability of $\Gamma$ is between two positive constants times this probability. The same statement holds after any deterministic time shift. In particular, by (10) and (9),
$$
 \Pr(Y_s\ge e^{u_0 L-o(L)})\ge e^{-(d-I)L-o(L)},\qquad z-I\le T.                  \tag{12}
$$
For the second assertion apply (9) to the displacement bin itself under the ordinary environment law, with its cap. Combining (5) and (12) gives $d-I\ge\kappa(1+u_0)$, since $d-I<1$.

Fix $\lambda$ from (7). The inequality $z-I\le T$ gives
$$
          1+u_0-(1-\kappa)\lambda>d-I.                                         \tag{13}
$$
In particular $1+u_0>\lambda$. We claim that for some deterministic $0\le i<m$ (allowed to depend on $L$),
$$
 \Pr(Y_{s-i}\ge e^{(u_0-\lambda)L})
               \ge e^{-(d-I-\kappa\lambda)L-o(L)}.                              \tag{14}
$$

To prove this, call the lower level $Q_0=e^{(u_0-\lambda)L}$. Use (6) going back to the last integer below $Q_0$ in $[s-m,s-1]$, or to $s-m$ if none exists. Every subsequent integer through $s$ has $Y\ge Q_0$ on the upper event of (12). In the second case the old term is at most $e^{-L}$ outside the exceptional set already estimated, which is negligible since $u_0>-1$. The event of too much integrated input in (6) is negligible as well. In the first case combine the initial term with the first subsequent integer, at cost of a bounded drift factor. Thus for some $k\in[s-m+1,s]$,
$$
       Y_k\ge Q_0,\qquad e^{R_{k,s}}(Q_0+W_k)\ge e^{u_0L-o(L)} .
$$
If $W_k>Q_0$, use the $\kappa$ moment conditional at $k$ and
$\mathbb E[W_k^\kappa\mathbf1_{W_k>Q_0}]\le Q_0^{\kappa-1}\mathbb E W_k$.
The probability costs at least $1+u_0-(1-\kappa)\lambda$ in the exponent. This is negligible by (13), even after summation. For $W_k\le Q_0$ the required future drift costs at least $\kappa\lambda$ in the exponent conditional on the past at $k$. Summing the bounds and using (12) proves (14). This step requires neither a lower bound on the prescribed input nor a tail law for a stationary composition.

### 2.3 Actual charges after the change of level

Use $s'=s-i$, $t'=t-i$ with the same shift from (14). Intersect the lower entrance event with the translated $\Gamma$. By the unused one-unit gap this has probability at least $e^{-(d-\kappa\lambda)L-o(L)}$. All suffix caps and drop estimates extend to $[s',t'+1]$ up to bounded changes. Using (4) and (9) for $V$, there are paths in this intersection with
$$
 M_V=\int_{s'}^{t'+1}V\le e^{(d-\kappa\lambda-1)L+o(L)},\qquad
 N_V=\int_{s'}^{t'+1}e^{R_{u,t'+1}}V(u)\,du
 \le e^{(d-\kappa\lambda+T-1)L+o(L)}.                                           \tag{15}
$$
Indeed intersect with the cap in the second integral and apply Markov to each quantity at four times its expectation bound divided by the intersection probability. By (7),
$$
 e^{D_bL+o(L)}M_V=o(1),\qquad N_V\le e^{(b-\lambda-\epsilon)L}
$$
for some fixed $\epsilon>0$ and all large $L$. We show that $x\ge1/2$ throughout the terminal unit on these paths.

Keep the realized functions $U,V$ fixed in $x'=rx(1-x)+U-V$. Drop $U$ to obtain a scalar lower comparison. Start auxiliary coordinates $A=1$, $B=F(s')/P(s')\ge Y_{s'}$ at $s'$ and evolve
$$
          A'=V(A+B),\qquad B'=rB-V(A+B).
$$
As long as $B$ stays positive, $B/(A+B)$ is that comparison by scalar order. Up to a possible first zero, $B(u)\le B(s')e^{R_{s',u}}$ and
$$
 A(u)\le e^{M_V}\left(1+B(s')\int_{s'}^u V(l)e^{R_{s',l}}\,dl\right).
$$
Put $B_{\rm free}(y)=B(s')e^{R_{s',y}}$. For each $s'\le y\le t'+1$, integrating the loss in $B$ gives
$$
 1-\frac{B(y)}{B_{\rm free}(y)}
 \le M_V+e^{M_V}
  \left(\frac{N_V}{B_{\rm free}(t'+1)}+
  \int_{s'\le l\le u\le y} V(l)V(u)e^{-R_{l,u}}\,dl\,du\right).                    \tag{16}
$$
The free terminal value is at least $e^{(b-\lambda)L-o(L)}$. The ordered integral is bounded by $e^{D_b L+o(L)}M_V^2$. Thus the right side tends to zero uniformly and there is no first zero. On the terminal unit $B_{\rm free}(y)$ differs from the free terminal value by only a bounded factor. There
$$
 \frac{A(y)}{B_{\rm free}(y)}
 \le e^{M_V}\big(1/B_{\rm free}(y)+e^{D_bL+o(L)}M_V\big)=o(1).
$$
This proves the claimed comparison, which includes the effect of two successive withdrawals on the odds.

Consequently $M_V\ge J_{t'}/2=e^{-j_*L+o(L)}$. This contradicts (15), since $d+j_*\le h+b<1+\kappa\lambda$. The converse criterion follows. Notice that it was the *commanded rate* event that moved across histories. The actual charge was estimated afresh.

## 3. Applying the criterion

For the half root take any positive $h$ strictly below the right side of (1). At a maximizing $\theta$ we have $2h+T<2$. For a contributing band $1-h\le b\le2h-1$ we get $D_b\le3h-2<1-h$ since $h<3/4$. Take $\lambda$ just above $2(h+b-1)\ge0$. This is possible below $b$ since $h+b/2<1$. At the limiting choice the last left side of (7) equals $2h-1+T<1$.

For (2) let $h<\kappa(2-\kappa)$ be positive and take $\theta=1$. Then $T=c\psi(1)\le cK\le(1-\kappa)^2<1-h$, hence $D_b<1-h$ and $2h+T<2$. Take $\lambda$ just above $(h+b-1)/\kappa\ge0$. This is below $b$ by $b\le h/\kappa-1$ and $h<\kappa(2-\kappa)$. The remaining strict inequality at the limiting choice is
$$
                    h+(1-2\kappa)b+\kappa T<1 .
$$
If $\kappa\ge1/2$, substitute $b\ge1-h$ and use $2h+T<2$. If $\kappa<1/2$, use $b<1-\kappa$ to bound the left side by $1-\kappa(1-\kappa)+\kappa T<1$.

The criterion gives the asserted lower bounds on the liminf of the exponent. A smaller value along a sequence would give rules within a factor two of the positive supremum and a strictly intermediate $h$ contradicting the criterion. Positivity follows from the constructions below.

## 4. Achievability

For a constant $u=a/4$ we have $P(s+y)\ge e^{-uy}P(s)$. We will use a return of size $j_0=e^{-b_0 L-o(L)}$, $b_0>0$, throughout the last unit of a good block of length $l_0+1$, where $l_0$ is a fixed positive multiple of $L$. Elsewhere the return is between zero and $j_0$. Suppose the total drift in its first $l_0$ units is at least $(1+b_0)L-O(L^{2/3})$. On the last unit, variation of constants retaining only the input during the first unit gives
$$
 F(s+y)\ge u e^{-u}P(s)\exp\{(1+b_0)L-O(L^{2/3})-2K-j_0(l_0+1)\}.
$$
Integrating the return into $P$ gives the block growth factor at least
$e^{-u(l_0+1)}(1+e^{-o(L)}\mathbf1_{\rm good})$. By the ergodic theorem on this deterministic block grid, a good-block probability at least $e^{-qL-o(L)}$ with $q<1$ gives $g\ge e^{-qL-o(L)}$ after division by block length and the negligible loss $u$. The grid is used for analysis only.

**Constant rates.** Fix $0<p_*<\kappa$. The odds $O=F/P$ satisfy
$$
 O'=rO+(1+O)(u-jO)\le(r+u)O+u.
$$
For small $a$, the stationary convolution $u\int_{-\infty}^t e^{R_{s,t}+u(t-s)}ds$ has $p_*$ moment at most $C u^{p_*}$ by unit age intervals and $\psi(p_*)+p_*u<0$ uniformly. The initial homogeneous term decays almost surely by the negative mean drift. Since $x\le\min(1,O)$, the almost-sure limsup time average of $x$ is at most $C a^{p_*}$ by ergodicity. Thus a sufficiently small fixed multiple of $a^{1-p_*}$ as a constant return is feasible. Take $b_0=1-p_*$, $l_0=(1+b_0)L/v$ and the $\kappa$ tilt for the whole block up to the last unit. This gives exponent at most $\kappa(2-p_*)$ for the limsup. Let $p_*\uparrow\kappa$. This proves the matching bound in (2) and the $3/4$ option in (1).

**Windows, half root.** It remains to consider the maximum in (1) when below $3/4$. Write
$$
 H_c(\theta)=(2\theta-c\psi(\theta))/(1+\theta).
$$
The numerator of its derivative is $2-c[(1+\theta)\psi'(\theta)-\psi(\theta)]$, nonincreasing by convexity. Choose a maximizer $\theta$. Use an observed duration $dL$, where $d=c$ except at the left endpoint $\theta=1/2$, where $d=4/(3v)\le c$ by the derivative test. Set
$$
 z=d\psi'(\theta),\qquad I=d(\theta\psi'(\theta)-\psi(\theta)),\qquad
 D_0=2-z-I .
$$
At the left endpoint and at every interior maximum $D_0=0$. At the right endpoint $D_0\ge0$. In each case direct substitution gives
$$
                  I+\tfrac12D_0=H_c(\theta)<3/4.
$$
In particular $b_0=1-I>0$. The policy uses only the last $dL$ units. Set
$$
 j(t)=j_0\,\mathbf1_{\{R_{t-dL,t}\ge zL-2L^{2/3}\}},\qquad
 j_0=\epsilon_0 e^{-b_0L-2\theta L^{2/3}} .
$$
The $\theta$ moment makes the expected return rate at most $C\epsilon_0 a$. With fixed small $\epsilon_0>0$, the sum of the rates already satisfies the time-average budget by ergodicity. Both rates are below any fixed positive cap eventually.

In the good block, first take an unobserved segment of length $D_0L/v$ with the $\kappa$ tilt if $D_0>0$, then the observed segment of length $dL$ with the $\theta$ tilt. Require each displacement within $L^{2/3}$ of its tilted center. The segment bounds give probability at least $e^{-(I+\kappa D_0)L-o(L)}$. The combined center is $(D_0+z)L=(1+b_0)L$. During the terminal unit the sliding observed displacement loses at most $2K$ beyond its tolerance, so $j=j_0$ throughout. This is precisely the preceding block estimate with $l_0=(D_0/v+d)L$. It supplies the matching limsup and completes the proof.

## Attribution and comparison

The model, the instantaneous baseline and the sufficient threshold are from [Liu, 1013](https://github.com/OpenRSI-Foundation/physics-commons/issues/1013). The [catalogue entry for 1080](https://openrsi.foundation/openrsi-physics/commons/p/PC-090065/) and its saved submission text credit Ren Asagiri with the general sharp threshold, including the strict subcritical gap, transfer of a final action and control of erasure. We credit that result and approach. The pinned manuscript was unavailable during comparison. We do not infer priority for any individual proof step from its absence. Our comparison is with the stated results. The proof above is self-contained. For related context on matrix growth and information see [Steinsaltz and Tuljapurkar](https://arxiv.org/abs/1809.04025), [Rivoire and Leibler](https://arxiv.org/abs/1010.5092) and [Kobayashi and Sughiyama](https://arxiv.org/abs/1703.00125).

