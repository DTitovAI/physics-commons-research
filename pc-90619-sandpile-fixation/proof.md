# Two choices at a fixed flux give a fixation bound of 29/36

**Claim.** For the symmetric two-particle model of [Physics Commons PC-90619](https://openrsi.foundation/openrsi-physics/commons/p/PC-090619/) with iid Poisson initial loads,
$$
                         \mu_c\ \ge\ 29/36=0.80555\ldots .
$$
This proves the requested 0.6 and the 0.8 milestone. The 0.9 milestone, the exact value and the endpoint behavior at criticality are outside this claim.

The comparison is with the lower bound $1/2$ in Podder and Rolla, [Uniform threshold for fixation of the stochastic sandpile model on the line](https://arxiv.org/abs/2001.04268), Theorem 1.1. Their theorem also covers biased jumps. Here symmetry is used. We use their stack formulation and Lemmas 2.4–2.5. We use the general idea of optimizing a stabilizing count profile in space, related to the odometer approach of Hoffman, Johnson and Junge for [activated random walk](https://arxiv.org/abs/2406.01731). All probabilistic estimates for paired jumps are proved below.

## 1. A sufficient certificate

Give each site an independent stack of pairs of independent fair directions. Write $L_i(h),R_i(h)$ for cumulative left and right counts in the first $h$ pairs. A vector of finite nonnegative integers $h_i$ on the whole line is enough if
$$
 s_i=\eta_i+R_{i-1}(h_{i-1})+L_{i+1}(h_{i+1})-2h_i\le1.
$$
Indeed, before the first legal toppling to exceed these counts in any finite interval with killing outside, that site has used its full allowance, and incoming counts are at most the displayed ones. It cannot topple. This proof needs no legal execution of the certificate itself.

We will have positive probability of such a certificate with $h_0=0$. Then the limiting legal count at zero is finite with positive probability and hence the Poisson-clock process fixates almost surely by the cited ergodic criterion. It suffices to treat every $\mu<29/36$.

Require $\eta_0=0$, and put $h_{-1}=h_0=h_1=0$. Construct the positive ray and reflect independently for the negative ray. Suppress the arguments $h_i$, and put $F_i=R_i-L_{i+1}$, so $F_0=0$. To leave one particle at site $i\ge1$, the required left count at $i+1$ is
$$
 c=R_i+1-\eta_i-F_{i-1}.
$$
If this nonnegative level is missed, its predecessor $c-1$ is attained because the jumps of $L$ have size at most two. Use that level and leave zero if no other retained history attains its own target. In either case, with $d_i$ the loss (zero or one),
$$
             s_i=1-d_i,\qquad F_i=F_{i-1}+\eta_i-1+d_i.                 \tag{1}
$$

## 2. Keeping alternatives at identical flux

At entry to site $i$ keep either one history of counts through $i$, or two with the same $F_{i-1}$ and distinct $R_i$ of the same parity. Let $B_i=0,1$ indicate one or two histories. The fresh stack at $i+1$ is shared. If any proposed level $c$ is attained, keep only histories attaining their own target, with all choices of the count giving that level. If all targets are missed, use all choices at their respective preceding levels. Thus all retained extensions have the same $d_i$ and $F_i$. Their left counts have one parity, so their right counts also have one parity since a pair has total two. Retain two distinct right totals if available, otherwise one. Ties can be settled lexicographically. Levels have finitely many choices almost surely.

Ignore the pairs RR for a moment. Successive positive increments of $L$ are independent, equal to 1 with probability $2/3$ and 2 with probability $1/3$. Independently, at each visited level including zero, the number of RR pairs before the next positive increment has distribution $(3/4)(1/4)^j$, $j\ge0$. The probability $p_c$ of skipping level $c$ satisfies
$$
 p_0=0,\quad p_1=1/3,\quad p_c=(2p_{c-1}+p_{c-2})/3,\qquad
 p_c=(1-(-1/3)^c)/4.
$$
Fix a small $\epsilon>0$ and require the smaller target to be at least $K$ so that $p_c\le1/4+\epsilon$.

* With one history the conditional mean loss is at most $1/4+\epsilon$. A repeat at the selected level gives a second choice, so $\Pr(B_{i+1}=1)\ge1/4$.
* With two, write the targets as $c,c+b$ with $b\ge2$ even. Conditional on skipping $c$, the positive-increment process lands at $c+1$, so the joint miss probability is $p_c p_{b-1}\le(1/4+\epsilon)/3$. In particular the two misses have not been treated as independent.
* With two histories, with probability at least $(3/4-\epsilon)\cdot4/9$ both targets are reached with a unit increment between them. Indeed, conditional on reaching $c$, the probability of this event in the next distance $b$ is $1-p_b-3^{-b/2}$. At $b=2$ this is $4/9$, and for larger even $b$ it is at least $3/4-1/9$. On this event the right totals differ, even before counting RR pairs, since every unit increment contributes one right jump. Off the event, select one usable level by the positive increments alone. An RR repeat there gives two right totals with probability $1/4$ independently of that selection. Consequently in the two-history case
$$
 \Pr(B_{i+1}=1)\ \ge\ 1/4+(3/4)(3/4-\epsilon)(4/9)=1/2-\epsilon/3.
$$
These estimates condition on the past and the current load, before revealing the fresh stack.

Take $a=2/9$. In both states the conditional expectation of $d_i-a(B_{i+1}-B_i)$ is at most $7/36+\epsilon$. The two zero-error bounds are $1/4-a/4$ and $1/12+a/2$, which coincide. This accounts for the possible disappearance of an alternative on the next step.

## 3. Survival with positive probability

Set $Y_i=F_{i-1}-a B_i$. Choose $\epsilon$ with $\mu-29/36+2\epsilon<0$. Given the past before revealing $\eta_i$, if $Y_i\le-H$ then $F_{i-1}\le-H+a$ and the smaller target is at least $1-\eta_i+H-a$. Choose $H$ large so the probability of a target below $K$ is at most $\epsilon/3$. To define a stopped process on this exceptional step, set $d_i=1$, $B_{i+1}=0$ and use (1) if the target is below $K$ (including negative targets). This gives a virtual flux until stopping. Its conditional expected increment is still at most $\mu-29/36+2\epsilon<0$ since $d_i-a(B_{i+1}-B_i)\le1+a$.

For clarity, a virtual step can be made a stopping failure without changing the estimate. Choose the stopping boundary $-H$ with $H>K+2$. On a target below $K$, the new virtual value is $F_{i-1}+\eta_i>1-K$, hence has already crossed the boundary. Stop at the first $Y_i>-H$. While running, $|\Delta Y_i|\le\eta_i+2$, which has a uniform exponential moment. Taylor's formula with remainder bounded by $\theta^2(\eta_i+2)^2 e^{\theta(\eta_i+2)}/2$ gives a fixed $\theta>0$ with conditional $\mathbb E e^{\theta\Delta Y_i}\le1$. Starting at $Y_i=-M<-H$, optional stopping at the boundary or a finite horizon gives an ever-crossing probability at most $e^{-\theta(M-H)}$ by taking the horizon to infinity.

For this start take $M$ empty sites $1,\ldots,M$ and prescribe only finitely many pairs. At step $i$ choose $h_{i+1}=R_i+i$ and require these first pairs at $i+1$ to be mixed. Then $s_i=1$, $F_i=-i$. Keep only one branch during this initialization. This event has positive probability, and the next load and next stack are fresh. Thus the probability of an infinite successful construction is positive. At every depth a retained history extends one at the preceding depth. The resulting finitely branching tree has an infinite branch, so compatibility does not require choosing an eventual winner in advance. The two rays and empty origin give the certificate in Section 1. $\square$
