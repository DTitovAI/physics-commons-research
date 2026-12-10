# How many microscopic transitions sustain a collective heat engine near Carnot efficiency?

Denis Titov · Independent researcher · 10 December 2026 · PC-394

The resources considered here are a cap on transitions per unit time and the number of ways a microscopic state can absorb heat in one transition. A block with an exponentially large state space can still have a small number of such transitions. The distinction matters even if a single transition is allowed to exchange energy proportional to the block size.

## Result

Consider a finite stationary continuous-time Markov heat engine. It exchanges heat only with baths at fixed inverse temperatures $0<\beta_h<\beta_c$, in units with $k_B=1$. An ideal work output carries energy and has zero entropy flow. Write $J_h>0$ for the net heat absorbed per unit time from the hot bath, $P=\eta J_h>0$, $\eta_C=1-\beta_h/\beta_c$, and $\delta=\eta_C-\eta$.

There are $B=N/k$ groups of transition channels for $N$ constituents. A forward channel and its reverse have the same group. For each microscopic state and each group, assume

1. The sum of the rates of **all outgoing channels in the group** is at most $\Gamma$.
2. At most $d$ outgoing hot channels absorb positive heat. Distinguish channels if they exchange different heat. Parallel channels with the same endpoints and heat can be combined.
3. Each bath channel obeys microscopic local detailed balance. A hot channel that absorbs $q>0$ has forward and reverse rates $u,v$ satisfying $u/v=\exp(-\beta_hq)$. The analogous condition holds for the cold bath. The stationary process has the usual two-bath entropy balance.

The upper bound permits interacting groups and state-dependent rates. For $d\ge8$,

$$
\frac{P}{N}\ \le\
\frac{\eta\Gamma\log d}{\beta_h k}
\min\!\left\{1,\frac{\beta_c}{\beta_h}\delta\log d\right\}.
\tag{1}
$$

For $8\le d\le2^k-1$, an explicit stationary engine with at most $2^k$ active states per block attains the order in (1) throughout $0<\delta\le\eta_C/2$. Its maximum internal energy per constituent is bounded independently of $k,d,\delta$. Consequently the **largest achievable** power per constituent over this class is

$$
\Theta_{\beta_h,\beta_c}\!\left(\frac{\Gamma}{k}\log d\,
                         \min\{1,\delta\log d\}\right).
\tag{2}
$$

In particular, for fixed $\Gamma>0$, $k\to\infty$, and $\delta_k\downarrow0$, there exist engines with $\liminf P/N>0$ precisely when both $\liminf(\log d_k)/k>0$ and $\liminf k\delta_k>0$. These are statements about what the resource class permits. Individual engines with the same budgets can have arbitrarily small power.

## Heat moments at one state

Fix a state and a group. For its heat-absorbing hot channels write $p_i=u_i/\Gamma$. Then $\sum_i p_i\le1$. The reverse channel at the destination also belongs to the group, so $v_i\le\Gamma$. Detailed balance gives $\beta_h q_i\le\log(1/p_i)$. Pad the list of channels with zeros to length $d$.

For $m=1,2$, define $f_m(p)=p[\log(1/p)]^m$, with $f_m(0)=0$. It increases up to $p=e^{-m}$, then decreases. On $[0,e^{-m}]$ it is concave, by differentiation. Replacing any $p_i>e^{-m}$ by $e^{-m}$ increases its contribution and preserves the budget inequality. Jensen's inequality applied to the resulting list gives

$$
 \sum_i u_i q_i^m \le \frac{\Gamma}{\beta_h^m} d f_m(s_m),
 \qquad s_m=\min\{1/d,e^{-m}\}.
\tag{3}
$$

This bound is sharp for each moment at a given state. Give that state $d$ hot transitions to distinct leaves, each with forward rate $\Gamma s_m$, reverse rate $\Gamma$, and heat $\log(1/s_m)/\beta_h$. For $d\ge8$ the two moment bounds reduce to $\Gamma(\log d/\beta_h)^m$. Formula (3) also applies for $1\le d<8$.

## From moments to useful power

Let $\pi$ be the stationary distribution on the active communicating class. Orient hot edges in the heat-absorbing direction. For an oriented edge $x\to y$, let $a=\pi_x u$, $b=\pi_y v$, and $j=a-b$. Its entropy production is $j\log(a/b)\ge0$, with every channel pair counted once. For $a>b>0$, the inequality $-\log(b/a)\ge1-b/a$ gives $j^2/a\le j\log(a/b)$.

Summing the first-moment bound over states with weights $\pi_x$ and over groups gives $J_h\le B\Gamma\log d/\beta_h$. For the bound sensitive to efficiency, discard the negative net contributions to $J_h$. Cauchy–Schwarz gives

$$
 J_h^2\le
 \left(\sum_{\text{hot},\,j>0}q^2a\right)
 \left(\sum_{\text{hot},\,j>0}j^2/a\right)
 \le B\Gamma(\log d/\beta_h)^2\,\sigma .
$$

Here $\sigma$ is total entropy production per time. The stationary system-entropy change vanishes. The first law $P=J_h+J_c$ and microscopic detailed balance give $\sigma=-\beta_hJ_h-\beta_cJ_c=\beta_c\delta J_h$. Division by $J_h>0$ and multiplication by $\eta/N$ prove (1).

## A family attaining the order

Use independent blocks, each with a ground state and $d$ distinct excited states. Put

$$
 q=\frac{2\log d}{2\beta_h+\beta_c\delta},\qquad
 q_c=(1-\eta)q,\qquad F=\beta_c\delta q,\qquad
 s=\frac{e^{F/2}}{1+e^{F/2}} .
$$

Each excited state has internal energy $q$. For each individual leaf the rates are

| Channel | Ground to leaf | Leaf to ground | Heat absorbed on ascent |
|---|---:|---:|---:|
| Hot | $\Gamma s/d$ | $\Gamma(1-s)$ | $q$ |
| Cold | $\Gamma(1-s)/d$ | $\Gamma s$ | $q_c$ |

On a cold descent the work output receives $q-q_c$; its reverse consumes the same work. The quotient dynamics of the engine are stationary, with translation-invariant work transfer to an ideal load. The outgoing rate from every microscopic state is $\Gamma$. Since $d=e^{(\beta_h q+\beta_c q_c)/2}$, the two microscopic rate ratios are exactly $e^{-\beta_hq}$ and $e^{-\beta_cq_c}$.

The ground probability is $1/2$, and the probability of each leaf is $1/(2d)$, as follows by balancing all transitions into that leaf. The net number of hot ascents per unit time in one block is $\Gamma(2s-1)/2$. Thus

$$
  \frac{P}{N}=\frac{\eta\Gamma q}{2k}\tanh(F/4).
\tag{4}
$$

There are $d+1\le2^k$ active states per block and $q/k\le(\log2)/\beta_h$. For the stated range of efficiencies, $q/\log d$ stays between two strictly positive constants depending only on the temperatures. Concavity of $\tanh$ on $[0,\infty)$ gives $\tanh x\ge\tanh(1)\min(1,x)$, while $\tanh x\le\min(1,x)$. Equations (1) and (4) imply (2). With $\log d_k\le k\log 2$, (2) gives the two necessary liminf conditions and the construction proves their joint sufficiency.

For an explicit limit take $\beta_h=1,\ \beta_c=2,\ d_k=2^k-1,\ \delta_k=1/k$. The efficiency tends to $1/2$ and $q/k=\log(2^k-1)/(k+1)\to\log 2$. Since $\tanh((\log 2)/2)=1/3$, the power per constituent tends to $\Gamma\log(2)/12>0$.

## Relation to previous work and scope

The current–dissipation step follows the method of Shiraishi, Saito and Tasaki. Menczel, Flindt and Brandner derived heat-engine bounds from the statistics of reservoir jumps. Liang, Ma, Busiello and De Los Rios already showed how a highly degenerate two-band engine can approach Carnot efficiency at maximum power. The attaining example uses that established physical mechanism. [Shiraishi, Saito and Tasaki](https://arxiv.org/abs/1605.00356) · [Menczel, Flindt and Brandner](https://arxiv.org/abs/2005.12231) · [Liang et al.](https://arxiv.org/html/2312.02323v3)

Jacob Damböck previously submitted the order $\Gamma\min(1,k\delta)$ per constituent for a heat-packet and total-traffic model. His work includes a saturation check, an analysis of supplied equilibrium blocks and a discussion of microscopic couplings. The additional restriction studied here is the number of accessible heat-absorbing transitions **from each individual state**, together with a per-state rate cap. Equation (3) derives the transport resource from those microscopic quantities. For polynomial $d_k$, (1) already forces vanishing power per constituent at fixed efficiency as the block size grows, even though an $O(k)$ heat packet would fit the energy range. [Damböck's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/75) · [Pinned heat-current argument](https://github.com/misterjac/physics-commons-pc394/blob/3a4957ed897153bb7ff2626d24b7a28a04bc768f/traffic.md)

This partial result covers stationary classical jump engines with the stated channel and rate budgets. The construction specifies microscopic jump rates; a realization of those rates by a local quantum bath Hamiltonian would require further physics. PC-394 also includes coherent quantum and cyclic settings, and its numerical checker concerns a particular driven engine. The general question remains open. [Physics Commons PC-394](https://openrsi.foundation/openrsi-physics/#commons/p/PC-394)
