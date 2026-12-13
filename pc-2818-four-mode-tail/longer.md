# A logarithmic delay at every length from five onward

This result concerns strictly positive data of the same [PC-2818 chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2818). It holds for arbitrary $\gamma>0$, both bath temperatures positive and every allowed $g$. It separates the estimate proved at length four from the remaining existence question.

## A lower bound uniform in the initial phases

Let $n\ge5$. Choose any $3\le j\le n-2$ and fix $R>0$. Put
$$
 I_1(0)=I_n(0)=1,\qquad I_j(0)=R,\qquad
 Z(0)=\varepsilon,\qquad Z=\sum_{2\le k\le n-1,\ k\ne j}I_k .
$$
All summands are positive with otherwise arbitrary allocation. Write $T_*=T_1+T_n$, $K=(16T_*)^{1/3}$. For all sufficiently small $\varepsilon>0$ put
$$
 t_\varepsilon=\frac{\log(1/\varepsilon)}{4(2R+K)}.
$$
With probability at least $1/2$, simultaneously on $[0,t_\varepsilon]$,
$$
 R/2<I_j(s)<2R,\qquad Z(s)\le \sqrt{\varepsilon}.                  \tag{10}
$$
The constant in the time bound is not optimized.

**Proof.** Denote the end actions by $B_1,B_n$. As in (2) of [the main proof](proof.md), the expected total cubic bath loss up to $t$ is at most
$$
 \mathbb E\int_0^t(B_1^3+B_n^3)\,ds\le T_*t+S(0)/\gamma .
$$
Indeed, the internal transfers cancel and both additional terminal losses are nonnegative. Set $t=t_\varepsilon$ and take $\varepsilon<1$ so small that $t\ge(R+3)/(\gamma T_*)$ and $2t\sqrt{\varepsilon}<\log 2$. Then the displayed expectation is at most $2T_*t$. By Markov's inequality the integral is at most $4T_*t$ with probability at least $1/2$. On this event Hölder's inequality on two copies of the time interval yields
$$
 \int_0^t(B_1+B_n)\,ds
 \le (2t)^{2/3}(4T_*t)^{1/3}=Kt .
$$

Stop at the first exit of $I_j$ from $(R/2,2R)$, or at $t$ if earlier. Since both neighbors of $j$ are interior, the action equations and cancellation of transfers within the sum defining $Z$ give
$$
 |(\log I_j)'|\le 2 Z,\qquad
 Z'\le 2 Z(I_j+B_1+B_n).
$$
Thus up to stopping,
$$
 Z(s)\le\varepsilon\exp(2(2R+K)t)=\sqrt\varepsilon,\qquad
 |\log(I_j(s)/R)|\le 2t\sqrt\varepsilon<\log 2.
$$
By continuity there can be no exit by $t$. This proves (10).

## Consequences

* For any fixed $\lambda>0$, there are no constants $C,\eta>0$ giving (1) of the main proof for all strictly positive initial data at this length. At $t=t_\varepsilon$ the left side is at least $e^{\lambda R/2}/2$. At each fixed $R$ the right side tends to $C$ as $\varepsilon\downarrow0$. Now take $R$ large.
* More generally, suppose for some $p>0$ and every positive state $a$ one has $\mathbb E_a\int_0^t S(s)^p\,ds\le C_0 t+V(a)$ for all $t$. On the above family one necessarily has
$$
 V(a)\ge \big(2^{-p-1}R^p-C_0\big)
      \frac{\log(1/\varepsilon)}{4(2R+K)} .
$$
For each sufficiently large fixed $R$ the initial cost must therefore diverge at least logarithmically, even though $S(0)\le R+3$.
* If a stationary probability on the positive sector exists, choose $R$ large enough that it assigns mass less than $1/4$ to $I_j>R/2$. The distance in total variation from that law is at least $1/4$ at every time through $t_\varepsilon$ for these initial states, using that single event.

The mechanism is already visible on the extended face $Z=0$, where $I_j$ is frozen. Estimate (10) quantifies it without ever leaving the positive sector. It does not imply nonexistence of a stationary law or failure of convergence from any one fixed positive initial state. In particular the earlier [subsequential occupation criterion](https://github.com/OpenRSI-Foundation/physics-commons/issues/870) still applies. An estimate depending singularly on small actions, or one restricted to a suitable single initial state, is compatible with (10).
