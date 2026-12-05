# Optimal heat for partial erasure with an imperfect, retained measurement record

A binary Markov system $X$ is initially correlated with a fixed classical record $Y$ of arbitrarily many finite outcomes. Write $\pi_y>0$ for the record probabilities and $p_y=\Pr(X=1\mid y)\in(0,1)$ for the initial posteriors. They may come from any one-shot measurement. During a given time $\tau$ the value $y$ is held fixed. Both directional rates of $X$ can be controlled separately on each record, consistent with a single heat bath through local detailed balance. Thus the energy difference and the rate scale can both be tuned. The only final constraint is the bit error probability $\Pr(X_\tau=1)=t\in(0,1)$. The final record correlations may vary. Charge heat $Q$ delivered to the bath during this control stage. Reading, storing and resetting the controller and producing the initial correlation are outside this heat account. Logs and information use nats.

The common resource $A$ is the allowed expected total number of jumps, averaged over the records. An instantaneous upper bound $\bar a$ on the *record-averaged* expected jump rate gives the same optimum for $A=\bar a\tau$. Assume $A>|\sum_y\pi_y p_y-t|$, which permits finite-cost protocols. Let $h$ be binary entropy and define $f_A(d)=2d\,\operatorname{artanh}(d/A)$ for $0\le d<A$, assigning $+\infty$ for $d\ge A$.

**Theorem.** The exact minimum heat is
$$
 \beta Q_{\min}=\sum_y\pi_y h(p_y)+
 \min_{\sum_y\pi_y r_y=t}\left\{-\sum_y\pi_y h(r_y)+f_A\!\left(\sum_y\pi_y|r_y-p_y|\right)\right\}.
$$
Its unique minimizing posterior vector is obtained by clipping **every** $p_y$ to a common interval $[\ell,u]$. More precisely, write $D=\sum_y\pi_y|r_y-p_y|$. There is $\lambda\in\mathbb R$ with
$$
 \ell=(1+\exp(\lambda+f'_A(D)))^{-1},\qquad
 u=(1+\exp(\lambda-f'_A(D)))^{-1},\qquad
 r_y=\min\{u,\max\{\ell,p_y\}\}.
$$
Here $f'_A(d)=2\operatorname{artanh}(d/A)+2(d/A)/(1-(d/A)^2)$. In particular, all posteriors between the thresholds are optimally left unchanged. A record above or below the interval is moved only as far as the corresponding endpoint.

**Derivation and attaining rates.** For fixed final posteriors, let $j_y$ be the forward probability flux minus the reverse flux, $a_y$ their sum. The conditional entropy production rate equals $2|j_y|\operatorname{artanh}(|j_y|/a_y)$. Jensen's inequality for the convex function $x\mapsto2x\operatorname{artanh}x$ with measure proportional to $\pi_y a_y\,dt$, followed by the total variation bound $\sum\pi_y\int|j_y|\,dt\ge D$, gives $\Sigma\ge f_A(D)$. The bound is attained. Interpolate each posterior linearly from $p_y$ to $r_y$, use $j_y=(r_y-p_y)/\tau$ and $a_y=|j_y|A/D$ on moving records. The two fluxes are $(a_y+j_y)/2$ and $(a_y-j_y)/2$. Divide by the respective source probabilities to obtain the rates. Idle records may have both rates zero. If $D=0$, keep all records stationary. This construction has constant record-averaged activity and a common current-to-activity ratio in absolute value. With one record, $D=|t-p|$, the usual discrete Wasserstein result. More generally $D$ is the conditional one-dimensional discrete transport distance. The fixed-endpoint bound and equal-force construction are established results. [Van Vu and Saito](https://arxiv.org/abs/2206.02684) · [Nagase and Sagawa, Eq. (15) and Appendix B](https://arxiv.org/abs/2503.12802)

By local detailed balance, $\Sigma=\beta Q+H(X_\tau\mid Y)-H(X_0\mid Y)=\beta Q+\Delta H(X)-\Delta I(X:Y)$. This gives the minimization formula. Strict convexity of negative binary entropy gives a unique optimum. There is an interior feasible point of finite cost: move the posteriors proportionally toward zero or one to reach the desired mean monotonically. The entropy slope at zero and one forces the minimizer into the interior; mixing any boundary minimizer toward that finite-cost interior point gives an entropy gain with divergent directional slope and finite change in the transport term. The budget singularity also excludes $D=A$. Introducing a multiplier for the mean constraint gives $h'(r_y)\in\lambda+ f'_A(D)\,\partial|r_y-p_y|$. Using $h'(r)=\log((1-r)/r)$ gives exactly the clipping equations. Conversely, these conditions suffice by convexity. A speed bound for fixed endpoints and allowed average activity rate follows by inversion, $\tau\ge D/[\bar a\tanh(\Sigma/(2D))]$ for $D>0$. The attaining protocol above saturates it.

## When does feedback move both posterior branches?

Let the two records be equiprobable, with initial posteriors $\epsilon$ and $1-\epsilon$, for $0<\epsilon<1/2$. Suppose $\epsilon<t<1/2$. Write the final ordered posteriors as $t-d,t+d$. The clipping theorem preserves their order. Set $D_0=1/2-t$, $\delta=1/2-\epsilon$, and $d_0=t-\epsilon$. Then $D=\max(D_0,|\delta-d|)$. For $d\ge d_0$, increasing $d$ increases the entropy cost and cannot lower the transport cost, so $0\le d\le d_0$. On this interval $D=\delta-d$. Define
$$
g(d)=\tfrac12[h'(t-d)-h'(t+d)],\qquad G(x)=2\operatorname{artanh}x+2x/(1-x^2).
$$
There is a unique $x_c\in(0,1)$ with $G(x_c)=g(d_0)$. The exact critical activity is $A_c=D_0/x_c$.

* If $D_0<A\le A_c$, then $d=d_0$. The branch initially at $\epsilon$ stays fixed. The other branch alone supplies the required change.
* If $A>A_c$, then $0<d<d_0$ is the unique solution of $g(d)=G((\delta-d)/A)$ in the finite-cost domain. Both branches move and partially decorrelate. For any finite $A$ the optimally retained record is still correlated with the bit.

Indeed the derivative of the objective at $d<d_0$ is $g(d)-G((\delta-d)/A)$. It increases strictly. The derivative is negative at zero if zero is feasible, or tends to minus infinity at the lower finite-cost boundary. Its sign at $d_0$ then gives the two regimes. If $0<t\le\epsilon$, setting both posteriors to $t$ simultaneously minimizes the transport and maximizes final conditional entropy, giving complete decorrelation.

**Information engine with unchanged bit marginal.** For $t=1/2$ and $0<\epsilon<1/2$, let $D\in(0,\min\{A,\delta\})$ denote the common magnitude of each branch's change. It uniquely solves $h'(\epsilon+D)=G(D/A)$. The net feedback-stage heat is negative for each $A>0$: the derivative of $h(\epsilon)-h(\epsilon+D)+f_A(D)$ at $D=0$ is $-h'(\epsilon)<0$. As $A\to\infty$ the optimal residual displacement $d=\delta-D$ satisfies $d=\delta/A+O(A^{-2})$, since $h'(1/2-d)=4d+O(d^3)$ and $G(x)=4x+O(x^3)$. Consequently the mutually shared information left in the record decays as $2\delta^2/A^2+O(A^{-3})$. The bit and record marginals in this example are unchanged. A full cyclic work claim would have to include the cost of restoring the initial correlations.

## Prior results and scope

Nagase and Sagawa derive the discrete fixed-endpoint activity cost and optimize feedback dissipation at fixed consumed information using an achievable Fano inequality. The physical-output marginal in their optimal construction is selected by that optimization. Here the experimenter prescribes the output marginal and the imperfect initial posterior vector, while information consumption is optimized to minimize actual bath heat. The clipping rule, one-branch/two-branch transition and residual-information law solve that endpoint choice explicitly. The recent study of optimal final distributions also treats erasure and feedback for overdamped diffusion. Different kinetic constraints, such as holding a particular directional rate fixed, need not yield the same finite-time bound. We make no claim for continuously monitored quantum jump feedback, or for closed-loop controller erasure costs. [Nagase and Sagawa](https://arxiv.org/abs/2503.12802) · [Optimizing optimal transport](https://arxiv.org/abs/2509.11314) · [Bit reset with activity and time constraints](https://arxiv.org/abs/2501.04439) · [Continuous quantum jump feedback](https://arxiv.org/abs/2611.08564)
