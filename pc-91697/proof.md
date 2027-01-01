# Summing crossing durations at the marginal directed-polymer moment

Denis Titov · [PC-91697](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91697) · [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17954)

## Claim

Use the simple symmetric nearest-neighbour walk from zero in $\mathbb Z^d$, $d\ge3$, with independent standard Gaussian space-time weights. Set $p=1+4/d$ and
$$
W_n(\beta)=E_0\exp\left(\beta\sum_{j=1}^n\omega_{j,S_j}-n\beta^2/2\right),\qquad
b=\sup\{\beta\ge0:\sup_n\mathbb E W_n(\beta)^p<\infty\}.
$$
Then, with constants depending on $d$,
$$
 c\,\frac{N}{\log N}\ \le\ \mathbb E W_N(b)^p\ \le\ C\,\frac{N}{\log N}
 \qquad (N\ge2).
$$
In particular the answer to the card is **yes** for $d=3$ and $p=7/3$. The lower bound is from [Junk and Lacoin, *The Near-Critical behavior for directed polymers in dimensions d ≥ 3*, arXiv:2612.34815v1](https://arxiv.org/abs/2612.34815v1), Theorem 2.1. All numbered inputs below refer to that preprint (JL). The upper bound supplies the logarithmic factor predicted in Remark 2.2.

The single-scale estimate (8.4) of JL uses a localization, a bridge and a large future partition function. We keep that mechanism. The change is to hold the entry deadline and terminal height fixed while varying the delay, then charge **durations** of consecutive crossings to one time interval on one rare event. Applying (8.4) with $N$ replaced everywhere by the delay would change the terminal height.

## Inputs and notation

By JL Proposition 1.1 and (1.3), $0<b<\beta_c$, $p^*(b)=p$, $\kappa=d(p-1)/2-1=1$. Fix $b$ and omit it. Write $\widehat W_n(x)$ for the same walk average with the factor $\mathbf1_{\{S_n=x\}}$ inserted. Set $W_0=1$, $W^*=\sup_{n\ge0}W_n$, $\tau_u=\inf\{n\ge0:W_n\ge u\}$, with infinity allowed. Write $\mathcal F_n$ for the environment through time $n$. A shift $\theta_{s,y}$ starts the walk at $(s,y)$, so the first new weight is in layer $s+1$.

Choose $\eta$ as in JL Theorem 5.1 with lower inverse temperature $b/2$. Put
$$
 R=R_N(\eta)=\inf\{r\ge0:\mathbb P(W_N\ge e^r)\le \eta e^{-pr}\},
 \qquad U=e^R,\qquad H=\{W^*\ge U\}.
$$
$R$ is finite by a higher finite-volume moment. Theorem 5.1, (5.4), and Theorem 3.6, (3.4), respectively give
$$
 \mathbb E W_N^p\le C R,\qquad \mathbb P(H)\le C U^{-p}.
 \tag{1}
$$
Lemma 5.7 gives fixed $D_0\ge4$, $B=\sqrt{D_0}$, $\delta,c_0>0$ such that for $1\le u\le U/D_0$, with $t=\tau_u$,
$$
 A_u=\{t\le N,\ W_t\le Bu,\ \max_z\widehat W_t(z)\ge\delta u\},
 \qquad\mathbb P(A_u)\ge c_0 u^{-p}.
 \tag{2}
$$
On $A_u$ choose a maximizing $z$ measurably at $t$ using a fixed tie order.

## A common event for all delays

Let $L$ be an even integer, $L_0\le L\le N$. In fresh environment use the finite box
$$
 \mathcal B_L=\{(s,y): L\le s\le 2L,\ \|y\|_\infty\le\sqrt L,\ s+|y|_1\ \text{even}\}.
$$
By JL Lemma 8.2(i), translated in time by the even integer $L$, for **every** $v\ge1$,
$$
 \mathbb P\{\exists(s,y)\in\mathcal B_L:\theta_{s,y}W^*\ge v L^{d/2}\}
 \ge c_1 L^{-1}v^{-p}.
 \tag{3}
$$
For each point of this box, with constants $a,\rho>0$ independent of the point and of $L$,
$$
 \mathbb P\{\widehat W_s(y)\ge a L^{-d/2}\}\ge \rho .
 \tag{4}
$$
Indeed, the mean equals the walk transition probability and is at least $2aL^{-d/2}$ by the simple random walk local central limit theorem on the admissible parity class, for large enough $L_0$. To see this directly, the Fourier multiplier is $d^{-1}\sum_i\cos\theta_i$. Its absolute value is strictly below one off neighborhoods of $0$ and $(\pi,\ldots,\pi)$ on the torus. The two contributions agree on this parity class. At $0$, scaling by $s^{-1/2}$ gives the multiplier to the power $s$ converging in $L^1$ on the rescaled neighborhood (extended by zero) to $\exp(-|\theta|^2/(2d))$ by Taylor expansion and Gaussian domination. Its inverse transform is bounded below on the compact range of $y/\sqrt s$. The $L^1$ convergence gives uniform error there after factoring out $s^{-d/2}$. JL Proposition 6.1 at $q=1+1/d<p$ gives $\|\widehat W_s(y)\|_q\le C L^{-d/2}$. The contribution to the mean above the threshold is at least $aL^{-d/2}$, so Hölder gives (4).

Fix $D\ge D_0$ strictly greater than $2B/\rho$. For $1\le u\le U/D$ set $v=M U/u$ with $M\ge1$ and $M\delta a>1$. We claim
$$
 \mathbb P\{t\le N,\ \tau_{Du}>t+L,\ H\}
 \ge c_2\, U^{-p}/L .
 \tag{5}
$$
Condition at $t$ on $A_u$. Apply (3) to the fresh layers shifted from $(t,z)$. When there is a success, select the lexicographically last successful $(s,y)$, ordering by time first. For a prescribed point the event that it is selected checks this point and only later points in the order. It therefore uses, given the entrance data, only layers strictly after $t+s$. In particular the intervening environment through $t+s$ keeps its original conditional law.

Under this selection, (4) still holds for the bridge $\theta_{t,z}\widehat W_s(y)$. Also, since $L\le s$ and $W$ is a nonnegative martingale, Doob's inequality conditional at $t$ bounds the probability of reaching $Du$ by $t+L$ by $W_t/(Du)\le B/D$. Earlier times are below $u$ and the entrance itself is below $Du$. Consequently the bridge succeeds and the crossing is delayed with conditional probability at least $\rho-B/D\ge\rho/2$. No independence between these last two tests is required. At such a success, restriction of walk paths at the two marked times gives
$$
 W^*\ \ge\ \widehat W_t(z)\,
    (\theta_{t,z}\widehat W_s(y))\,
    (\theta_{t+s,z+y}W^*)
 \ \ge\ \delta u\,a L^{-d/2}v L^{d/2}>U.
$$
The supremum may be taken after the finite-time concatenation inequality. Summing over the disjoint selections and using (2) and (3) gives (5), since $u^{-p}v^{-p}=M^{-p}U^{-p}$.

## Charging the elapsed times

Let $m=\lfloor R/\log D\rfloor$ and $t_j=\tau_{D^j}$ for $0\le j\le m$. For $0\le j<m$ put
$$
 Y_j=\begin{cases}
 \min\{t_{j+1}-t_j,N\},&t_j\le N,\\
 0,&t_j>N .
 \end{cases}
$$
An infinite right endpoint gives length $N$ when the start qualifies. The nonempty intervals $[t_j,t_j+Y_j)$ are disjoint subsets of $[0,2N)$ since first passage times are nondecreasing. Simultaneous crossings have length zero. Thus
$$
 \sum_{j<m}\mathbb E[\mathbf1_H Y_j]\le 2N\mathbb P(H)\le 2CN U^{-p}.
 \tag{6}
$$
For each $j<m$, $D^j\le U/D$. For even $L_0\le L<N$ the event on the left of (5) is exactly $H\cap\{Y_j>L\}$. The integer tail sum gives, for all sufficiently large $N$,
$$
 \mathbb E[\mathbf1_H Y_j]
 \ge c_2 U^{-p}\sum_{\substack{L_0\le L<N\\ L\ {\rm even}}}\frac1L
 \ge c_3 U^{-p}\log N .
$$
Delays at distinct $L$ can be nested. Their indicators count time, so no disjointness across $L$ is needed. Combining with (6) and cancelling the same positive $U^{-p}$ gives $m\le C'N/\log N$. Hence $R<(m+1)\log D\le C''N/\log N$, also when $m=0$. Now (1) proves the upper bound. The finitely many smaller $N\ge2$ are absorbed into the constant by finiteness of the Gaussian moments. This proves the claim.

## Consequences for the moment Lyapunov exponent

In the same Gaussian setting put $f(q,\beta)=\lim_{n\to\infty}n^{-1}\log\mathbb E W_n(\beta)^q$ (JL §1.4). At this marginal point, as $h\downarrow0$,
$$
 f(p+h,b)\asymp \frac{h}{|\log h|},
 \qquad f(p,b+h)\asymp \frac{h}{|\log h|}.
$$
Here is the deduction to specify the logarithm precisely. Write $g(h)$ for either quantity. The first is nondecreasing by convexity of log moments and $\mathbb E W_n=1$. For the second, add independent Gaussian disorder of variance $\beta_2^2-\beta_1^2$ to pass from $\beta_1$ to $\beta_2\ge\beta_1\ge0$. Conditional expectation over the added layer of disorder recovers the old normalized partition function, so Jensen gives monotonicity.

By JL (5.4) and the bounds proved or quoted above, $R_N\asymp N/\log N$. For the second quantity one can use a compact interval inside $(0,\beta_c)$ containing $b$ and with left endpoint $b/2$, so the same choice of $\eta$ applies. JL (5.5) and (5.7), respectively, give fixed positive constants $a_1,A_1,c_1,C_1$ such that for large $N$,
$$
 g(a_1/R_N)\le C_1/N,\qquad g(A_1/R_N)\ge c_1/N .
$$
Take $N=\lfloor \lambda |\log h|/h\rfloor$. Then $(\log N)/N\sim h/\lambda$. A sufficiently small fixed $\lambda$ makes $a_1/R_N\ge h$, giving the upper bound. A sufficiently large fixed $\lambda$ makes $A_1/R_N\le h$, giving the lower bound. Thus the linear upper estimates at $\kappa=1$ in JL Theorems 2.4 and 2.7 can both be sharpened to the order of their stated lower estimates. This concerns moment growth at $b<\beta_c$. The singularity of the quenched free energy at $\beta_c$ is a different question.
