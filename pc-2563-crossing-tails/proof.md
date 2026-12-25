# Inferring dissipation from the fast tail of adjacent crossings

## 1. Observation and result

Use unit masses, unit circumferences and Boltzmann constant one. Consider any finite number of coupled coordinates on a torus, with velocities on Euclidean space,
$$
 dX_i=V_i\,dt,\qquad
 dV_i=(F_i(X)-\gamma_i V_i)\,dt+\sqrt{2\gamma_i T_i}\,dB_i .
$$
The noises are independent, the constants $\gamma_i,T_i$ are strictly positive, and the forces are smooth periodic position functions, with arbitrary interactions. Work in a stationary law with a smooth strictly positive density. Time reversal negates velocity. Parameters, forces and the stationary law need not be supplied to the estimator. For a ring of known length one can always use turns as the position unit, rescaling velocity, force and velocity variance accordingly.

Observe just one coordinate. Drop its subscript. Record both directions at both cuts $0,d$ with $0<d<1$ and $d\ne1/2$. Each event reverses to the opposite direction at the same cut. Write $\nu_{I\to J}(du)$ for successive-pair intensity per unit observation time by duration. Let
$$
 j=\sum_J\int_0^\infty(\nu_{0+\to J}-\nu_{0-\to J})(du).
$$
For an oriented gap $\ell$ from one cut to the next in direction $\epsilon=\pm1$ let
$$
 H_{\ell,\epsilon}(s)=\int_{(0,\ell/s]}\nu_{\text{start}\,\epsilon\to\text{end}\,\epsilon}(du).
$$
For positive direction, $d$ goes from 0 to $d$, and $1-d$ from $d$ to 0. In a separate one-cut experiment the next cut along a turn is the same cut and $\ell=1$. All pairs must be **successive**, including when recrossings are recorded. Frequencies in logs are numerical values in a fixed time unit.

For $\ell_1=d,\ \ell_2=1-d$, define
$$
 A=\lim_{s\to\infty}\frac{6\log [H_{\ell_1,+}(s)/H_{\ell_2,+}(s)]}
 {(\ell_2-\ell_1)s}.
$$
Then the full stationary entropy production rate obeys
$$
 \boxed{\quad \Sigma\ \ge\ A j^2,\qquad A=\gamma/T.\quad} \tag{1}
$$
This uses only the specified frequencies and the observation geometry. It is nonzero for nonzero winding and sharp for constant drive on a single ring. It remains valid with unobserved interacting particles. Section 6 gives **exact recovery with a single signed cut** on a driven ring with an arbitrary smooth periodic potential. These are identifiability results for exact frequencies. No finite-data accuracy is asserted.

## 2. Stationarity, tails and odd velocities

Here are details to justify the tail and entropy manipulations. Let $\rho$ be the invariant density, $L$ the backward generator and $L^*$ its adjoint. With $M_0=\exp(-\sum_i v_i^2/(2T_i))$ and $r=(1+|v|^2)^{1/2}$ one has
$$
 c M_0 e^{-Kr}\le\rho\le C M_0 e^{Kr}
$$
for suitable constants. Indeed, dividing $L^*(M_0 e^{\pm Kr})$ by that function gives
$$
 \sum_i F_i v_i/T_i \mp K\sum_i\gamma_i v_i^2/r + O_K(1).
$$
Take $K$ large. The upper barrier has strictly negative adjoint outside a large ball, and the lower one strictly positive. Choose the multiplicative constants by compactness on the ball. For either proposed inequality let $w$ be its left side minus its right side. Then $L^*w>0$ on $\{w>0\}$. Distributionally $L^* w_+\ge 1_{\{w>0\}}L^*w$ by convex approximation of positive part (the zero-order discrepancy tends to zero locally, and the diffusion term from convexity is nonnegative). Test against smooth nonnegative cutoffs equal to one on $|v|\le N$, zero for $|v|\ge2N$, scaled from one fixed cutoff. Their $L$ images are uniformly bounded and supported in the outer annulus. Integrability of $w_+$ forces the positive set to be empty. This comparison also applies to the barriers in Section 6.

For the thermal model the steady rate equals mean heat into the baths divided by the respective temperatures, summed over baths. The Stratonovich drag and noise contributions give
$$
 \Sigma=\sum_i\gamma_i(E V_i^2/T_i-1)
       =\sum_i\frac{\gamma_i}{T_i}E[(V_i+T_i\partial_{v_i}\log\rho)^2].
$$
Indeed, the Itô correction to noise power is $\gamma_i T_i$. In the stationary equation the transport $(v,F)$ is divergence free. Testing against $\log\rho$ yields $\sum_i\gamma_i T_i E[(\partial_{v_i}\log\rho)^2]=\sum_i\gamma_i$. For justification insert the cutoffs above. Boundary terms with derivatives of $\rho$ times $\log\rho$ can be integrated again using $\partial(\rho\log\rho-\rho)$, and vanish by the two envelopes. Choose radially decreasing cutoffs for monotone convergence of the square. Expanding the squares now gives the formula. Jensen and $\int\partial_{v_i}\rho=0$ imply $\Sigma\ge(\gamma/T)(E V)^2$.

The tagged position has bounded density and $C^1$ sample paths. Almost surely no cut is touched with velocity zero. On a fixed time window, if such a touch occurs and the velocity modulus of continuity on mesh $a$ is at most $e$, a grid point has position within $ea$ of the cut. A union bound gives $O(e)$, then let $a$ and finally $e$ decrease to zero. Crossings are finite on compact intervals since an accumulation would give a tangency. There are finite expected counts by approximating a directed count by
$$
 (2h)^{-1}\int 1_{\{\operatorname{dist}(X_u,\text{cut})<h\}}(\epsilon V_u)_+\,du
$$
and using transversality, Fatou and the envelopes. Each event has a successor up to intensity zero since at most one event can be last on an entire trajectory. Thus row sums are the actual directed crossing rates. The number of positive crossings of 0 minus negative ones differs from the lifted displacement by at most one. Taking expectations on long intervals gives $j=E V$. This procedure retains the crossing flux from odd velocities. It uses neither an unweighted velocity law at a hit nor a Markov assumption on the recorded events.

Write $m(v)=\varphi_T(v)\exp(h(v))$ for the tagged velocity density with $\varphi_T$ the centered Gaussian density of variance $T$. Integrating stationarity in all other variables gives
$$
 (\gamma v-E[F\mid V=v])m+\gamma T m'=0,\qquad
 h'(v)=E[F\mid V=v]/(\gamma T).
$$
The first flux is constant in distributions and vanishes by integrability (test against translates of a compact bump). Hence $h$ has a globally Lipschitz representative. We will eliminate it without estimating the force.

## 3. The short-duration expansion

For either signed gap, including one full turn, we claim
$$
 \log H_{\ell,\epsilon}(s)=
 -\frac{s^2}{2T}+h(\epsilon s)-\frac{\gamma\ell s}{6T}+o(s). \tag{2}
$$
We compare deterministic time windows. Set $t=\ell/s,\ \eta=s^{-3}$. Let $E_a$ be the event that the required consecutive pair occurs entirely inside a window of length $a$. Stationarity gives
$$
 P(E_t)\le tH_{\ell,\epsilon}(s),\qquad
 \eta H_{\ell,\epsilon}(s)\le E[1_{E_{t+\eta}}(t+\eta)\sup_{[0,t+\eta]}|V|/\ell].
 \tag{3}
$$
For the second inequality count starts in the first $\eta$ with duration at most $t$. Their travel intervals have disjoint interiors and each requires variation at least $\ell$. In particular we never estimate a pointwise density at a hitting time.

On any short interval of length $a$ replace the tagged velocity dynamics by free Ornstein–Uhlenbeck dynamics with the same initial joint law. All other coordinates may retain their forces. The log probabilities of events of cost $O(s^2)$ under the free law change by $o(s)$ for $a\to0$. More precisely, bounded-drift Girsanov in either direction and Hölder give for $q>1$
$$
 P(E)\le P_0(E)^{1-1/q}\exp(Cqa)
$$
and the reverse with $P,P_0$ interchanged. This follows by bounding the $q$th moment of the exponential martingale by $\exp(Cq(q-1)a)$. Take $q=s/\sqrt a$. The same estimates transfer one-sided upper or lower bounds of this log order.

Under $P_0$ one can first sample the tagged initial velocity from $\varphi_T$, retain the true conditional law of all initial positions and other velocities, and weight by $\exp(h(V_0))$. Before weighting, the tagged velocity is stationary Gaussian with covariance $T e^{-\gamma|u-v|}$. The oriented displacement $D_r$ over any interval of length $r$ then has variance
$$
 W_r=\frac{2T}{\gamma^2}(\gamma r-1+e^{-\gamma r})
    =Tr^2(1-\gamma r/3+O(r^2)).
$$
For $r=t$ or $t+\eta$ its density at $\ell+O(\eta)$ has logarithm
$$
 -s^2/(2T)-\gamma\ell s/(6T)+O(\log s).
 \tag{4}
$$
The term linear in $s$ is essential.

## 4. Upper estimate

Take $r=t+\eta$. For the true dynamics on this window, the contribution of $\sup|V|>s^{3/2}$ in (3) is $O(e^{-c s^3})$ by the initial Gaussian envelope, bounded force and the Brownian maximum bound in the integrating-factor solution. On the complementary event the factor in (3) costs only a power of $s$. A pair requires $\sup|V|\ge\ell/r$. If the velocity changes sign anywhere in the window, the oscillation must therefore be at least $\ell/r$. Under the cutoff the drift contributes only $O(r s^{3/2})=O(\sqrt s)$ to the oscillation, so this event has probability $O(e^{-c s^3})$ as well. Otherwise the window's oriented displacement is at least $\ell$.

Compare that displacement event to the free law. Before weighting, given $D_r=w\ge\ell$, the conditional mean of $V_0$ is $\epsilon T(1-e^{-\gamma r}) w/(\gamma W_r)$, the conditional variance at most $T$. Lipschitz continuity thus bounds the conditional mean of the weight by
$$
 C\exp(h(\epsilon s)+C(w-\ell)/r).
$$
Integrating against the Gaussian tail costs at most (4) plus $h(\epsilon s)+O(\log s)$ in the logarithm, since $\ell/W_r-C/r$ is positive of order $s^2$. Equations (3) and the comparison prove the upper half of (2).

## 5. Lower estimate without a phase assumption

Prepend a preparation interval of length $\tau=s^{-1/4}$ to the window of length $t$. This leaves its true probability unchanged by stationarity. Use the free comparison over $a=\tau+t$ and first work before weighting. Require the oriented displacement over $[\tau,\tau+t]$ to be in $[\ell+2\eta,\ell+3\eta]$, at log probability (4) with an additional $O(\log s)$.

Conditionally on any such displacement, with probability tending uniformly to one, the velocity has the prescribed sign throughout this window and $|V_0-\epsilon s|\le C s\tau$. Indeed, Gaussian regression on the displacement gives mean $\epsilon s+O(1)$ on the window, and the mean at zero is the left-endpoint mean multiplied by $e^{-\gamma\tau}$. The centered residuals have uniformly tight suprema. They have the law of the unconditioned centered process minus its projection on a single standardized Gaussian, whose coefficients are bounded by $\sqrt T$. On this restricted event the weight is at least $\exp(h(\epsilon s)-O(s\tau))$.

It remains to put the starting position of that fast passage just behind the required cut. Given the initial position, $V_0,V_\tau$ and the window velocity path, the free integral of velocity over $[0,\tau]$ still has an independent Gaussian bridge residual of variance
$$
 \frac{2T}{\gamma}\left(\tau-\frac2\gamma\tanh(\gamma\tau/2)\right)
 \sim\gamma T\tau^3/6.
$$
Indeed subtract from $W_\tau$ the endpoint projection variance $2[T(1-e^{-\gamma\tau})/\gamma]^2/[T(1+e^{-\gamma\tau})]$. The future noises are independent and the initial phase may have any dependence on $V_0$. Modulo one, the chance of landing at directed distance between $\eta/2$ and $\eta$ behind the cut is at least $c\eta\tau^{-3/2}e^{-C/\tau^3}$ uniformly in the mean, by taking a nearest translate. Its logarithmic cost is $o(s)$. This step avoids assuming a uniform position conditional on very high velocity.

The monotone observation interval now contains both required crossings consecutively. Applying the reverse Hölder comparison and (3) proves the lower half of (2). Subtraction at equal $s$ for two unequal gaps cancels both the leading cost and the unknown $h(\epsilon s)$ and proves (1). Either gap also determines $1/T=\lim -2\log H_{\ell,\epsilon}(s)/s^2$.

## 6. Exact rate with one cut on a driven ring

For one particle put $F(x)=\gamma b-U'(x)$ with smooth periodic $U$. Every smooth position force on the circle has this form by subtracting its spatial mean. Define $H_{1,\pm}$ in the single-cut stream and compute $T$ as above. Put
$$
 c_\pm=\lim_{s\to\infty}s^{-1}(\log H_{1,\pm}(s)+s^2/(2T)).
$$
Then
$$
 \boxed{\quad \gamma/T=-3(c_++c_-),\quad b=T(c_+-c_-)/2,\quad
 \Sigma=(\gamma/T)b j.\quad}
$$
To see this use $M=\exp(-[(v-b)^2/2+U]/T)$. Direct differentiation gives
$$
 M^{-1}L^*(M f(v))=\gamma T f''+[-\gamma(v-b)+U']f'+ b U'f/T.
$$
For $f=(1+(v-b)^2)^{\pm p}$ the right side divided by $f$ is $\mp2\gamma p+b U'/T+o(1)$ at large $|v|$. Choosing $p$ sufficiently large and applying the comparison of Section 2 gives upper and lower bounds by constants times the respective barriers. Hence $h(v)=bv/T+O(\log(2+|v|))$. Now (2) gives the two coefficients. The energy balance for $V^2/2+U$ yields $\gamma(E V^2-T)=\gamma b j$, proving exactness. For constant drive $j=b$ and both observation schemes attain $\gamma b^2/T$.

This also explains the limitation of the two-cut lower bound. It need not capture dissipation in hidden coordinates. Adding an independent driven ring leaves all tagged frequencies unchanged and increases the full rate by an arbitrarily large amount. No forward/reverse log ratio of successive events is assumed to be a thermodynamic rate.
