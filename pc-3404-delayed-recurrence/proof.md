# Delayed diffusive feedback by a finite observability test and a local history estimate

## 1. A sufficient criterion

[PC-3404](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3404) asks for checkable conditions. We give a class with arbitrary finite dimension, a possibly degenerate target, imperfect detection, and an observer that may start from a different density matrix. There is a single real observation. All matrices below act in finite dimension.

Let $Z=Z^*$ have largest eigenvalue $z_+$ with projection $0<P<I$ and separation $g>0$ from the rest. Write $q(R)=1-\operatorname{tr}(PR)$ for the population outside the target. Let $H_0,H_1$ be Hermitian, $[H_0,P]=0$, $h=\|PH_1(I-P)\|$, $\kappa>0$, and $0<a\le\sqrt\kappa$. Put
$$
 \begin{aligned}
 \mathcal L_u R&=-i[H_0+uH_1,R]+\kappa(ZRZ-\tfrac12\{Z^2,R\}),\\
 \mathcal B R&=a(ZR+RZ),\qquad m(R)=2a\operatorname{tr}(ZR),\\
 B(R)&=\mathcal B R-m(R)R.
 \end{aligned}
$$
The true conditional state $\rho$ and the observer $\sigma$ use the same control and record, in Itô form
$$
 \begin{aligned}
 dY_t &= m(\rho_t)\,dt+dW_t,\\
 d\rho_t &=\mathcal L_{u_t}\rho_t\,dt+B(\rho_t)dW_t,\\
 d\sigma_t &=\mathcal L_{u_t}\sigma_t\,dt+B(\sigma_t)(dY_t-m(\sigma_t)dt),\\
 u_t&=f(q(\sigma_{t-\tau})).
 \end{aligned}                                                               \tag{1}
$$
Here $W$ is a standard Brownian motion, $\tau>0$ is a fixed information delay and $f$ is real Lipschitz on $[0,1]$ with $f(0)=0$. Let $K$ be a Lipschitz bound and $u_*=f(1)$. In particular $|f(s)|\le K s$.
The feedback term vanishes for histories supported on the target. For any fixed $C\ge1$ admit **every** continuous pair of initial density-matrix histories on $[-\tau,0]$ obeying pointwise
$$
 c\,\sigma\ \le\ \rho\ \le\ Cc\,\sigma\qquad\text{for some }c>0,                 \tag{2}
$$
in the matrix order. The scalar can depend on the time. This includes every history with identical state and observer, even pure states, and allows comparable mixed states. It excludes a filter locked at the target while the plant is orthogonal. Condition (2) is preserved, as proved below.

For a record of constant slope $v$ define the finite linear operator
$$
 M_{u,v}=\mathcal L_u-\tfrac12\mathcal B^2+v\mathcal B .
$$
The star on this operator denotes the adjoint for the trace pairing. The global test is a single strict matrix inequality for some $\ell>0$,
$$
 G_\ell=\int_0^\ell \exp(t M_{u_*,0}^{*}) P\,dt \ >\ 0 .                \tag{3}
$$
The integral is a block of a finite matrix exponential, including for a singular generator. For example apply the exponential of the block matrix with top row $(M_{u_*,0}^{*},P)$ and bottom row zero to the column $(0,1)$ at time $\ell$, treating $P$ as a column in matrix space.

Equivalently, if the Hilbert space dimension is $n$, the finite linear conditions
$$
 R\ge0,\quad \operatorname{tr}R=1,\qquad
 \operatorname{tr}(P M_{u_*,0}^{\,j}R)=0\quad(0\le j<n^2)
$$
must be infeasible. Indeed by the positivity proved in §2, vanishing of the integral for a state is equivalent to vanishing of the nonnegative continuous integrand throughout the interval. Its derivatives at zero then vanish. Conversely Cayley–Hamilton on the space of matrices and the exponential series give identical vanishing from these $n^2$ tests. Thus positivity in (3) holds for every $\ell>0$ if it holds for one.

For the local test choose $0<r<1$ and $\lambda>0$ with
$$
 A=\tfrac12 a^2 g^2(1-r)^2,\qquad b=hKC\sqrt r,\qquad
 \lambda+b e^{\lambda\tau}\le A.                                               \tag{4}
$$
For fixed finite $\tau$, these choices exist by taking $r$ small and then $\lambda$ small. A common choice of local parameters works for all $0<\tau\le\tau_*$ by using $\tau_*$ on the left.

**Conclusion.** Write $p_t=q(\rho_t)$, $V_t=\sqrt{p_t}$ and use the history error
$$
 d_t=\sup_{-\tau\le s\le0}\max\{V_{t+s},\sqrt{q(\sigma_{t+s})}\}.
$$
Under (1)–(3) the hitting time of $\{d_t\le d_*\}$ for any $0<d_*<1$ has a uniform geometric tail on a fixed time grid, including from the orthogonal face. Under (4), until the first exit $\zeta=\inf\{t\ge0:p_t\ge r\}$ from histories with initial $\sup p_s<r$, the functional
$$
 F_t=V_t+b\int_{-\tau}^0 e^{\lambda(\tau+s)}V_{t+s}\,ds                          \tag{5}
$$
satisfies the nonnegative supermartingale estimate for $e^{\lambda(t\wedge\zeta)}F_{t\wedge\zeta}$. In particular,
$$
 \mathbb E[e^{\lambda\zeta};\zeta<\infty]\le F_0/\sqrt r,\qquad
 \mathbb E[V_t;\zeta>t]\le F_0e^{-\lambda t}.                                  \tag{6}
$$
Together the two tests give constants $D,\gamma>0$, uniform over admissible histories, with
$\mathbb E d_t^\theta\le D e^{-\gamma t}$ for any fixed $0<\theta<1$, and almost sure convergence to the target face. The exponent and prefactor can depend on the model, delay and $\theta$.

This error controls the distance to density matrices supported on $P$. Indeed the trace-norm distance is at least $q(R)$ and at most $4\sqrt{q(R)}$, by normalizing $PRP$ when nonzero and bounding the cross block by $\sqrt{q(R)(1-q(R))}$ in trace norm using the two factors of $R^{1/2}$. The case $PRP=0$ follows from the diameter bound. The invariant target consists of histories with both states supported on $P$, allowing motion within that subspace.

## 2. Continuous records, positivity and the observer

For a common control path consider $dR=\mathcal L_u R\,dt+\mathcal B R\,dY$ for an unnormalized input with trace one. The quotient rule for $R/\operatorname{tr}R$ gives the corresponding normalized equation (1). Use record increments relative to the start of each experiment. The substitution $R_t=e^{Y_t\mathcal B}D_t$ gives
$$
 \dot D_t=e^{-Y_t\mathcal B}M_{u_t,0}e^{Y_t\mathcal B}D_t .                     \tag{7}
$$
This follows directly by Itô's formula for $[Y]_t=t$. Equation (7) also defines a solution for every continuous record starting at zero. For an absolutely continuous record with slope $v_t$, the recovered $R$ satisfies $\dot R=M_{u_t,v_t}R$. The quadratic variation correction in the generator is retained even for the zero record.

For any prescribed record and control, (7) defines a positive linear propagation. In fact
$$
 M_{u,0}R=D_u R+R D_u^*+(\kappa-a^2)ZRZ,\qquad
 D_u=-i(H_0+uH_1)-(\kappa+a^2)Z^2/2 .
$$
Conjugation by $e^{Y\mathcal B}$ is congruence by $e^{aYZ}$. In (7) the first two terms are still of left and adjoint-right form, and the last term is unchanged. Variation of constants starting with the invertible congruence for the first two terms adds only positive terms for positive input, by the convergent integral iteration on finite time intervals. Thus a nonzero positive input has positive trace. For bounded records on a finite horizon the transformed coefficients are uniformly bounded over all allowed controls. The smallest singular value of the fundamental matrix of the first term is bounded below by the exponential of minus the integrated norm of its coefficient. This gives a uniform positive trace lower bound, including the final congruence. A uniform upper bound follows from the linear equation.

Both inputs are propagated by the same positive map once the actual record and control path are fixed. The two order inequalities in (2) persist before normalization. Dividing by traces only changes the scalar $c$. By taking traces, $1/C\le c\le1$ for normalized inputs. In particular
$$
 p_t\le C q(\sigma_t),\qquad q(\sigma_t)\le C p_t .                             \tag{8}
$$
The delayed controller is specified by the initial history on the first delay interval and by previous intervals thereafter. This proves the deterministic construction by steps. It also gives uniform continuity in the following form. For a fixed horizon $L$ and bound on the sup norms of two records, the sup difference of the two normalized trajectories with the same initial history is at most $K_L$ times the sup record difference. In (7) subtract the equations, use the uniform bounds above and Lipschitz continuity of the matrix exponentials on the bounded scalar interval. The control difference at time $s$ is bounded by a constant times the supremum of previous state differences, or zero for a negative delayed argument. Normalization is Lipschitz by the trace lower bound. The resulting inequality $e(t)\le c_L\|Y-Y'\|_\infty+c_L\int_0^t e(s)\,ds$ for the running sup difference gives the assertion. No uniform modulus of continuity of initial histories is required.

The stochastic system is well posed. One may first solve its locally Lipschitz equations by steps up to exit from a bounded open set containing the density matrices. With the resulting common record and controls, normalized linear solutions agree by uniqueness and stay in the density matrices, preventing exit. Future Brownian increments are independent at stopping times and the same unique construction restarts from the observed history. This justifies conditional use of the estimates below.

## 3. A path into the whole history neighborhood

Fix $0<\delta<1$ so small that
$$
 \lambda_{\min}(G_\ell)>\delta\big(\ell+\|H_1\|K\ell^2\big).                    \tag{9}
$$
First drive the deterministic record of §2 with slope zero until the observer population $x=\operatorname{tr}(P\sigma)$ reaches $\delta$, taking time zero if already there. This occurs by $\tau+\ell$. Otherwise $|u-u_*|\le K\delta$ throughout $[\tau,\tau+\ell]$, since the delayed argument now looks back only at times from zero onward.

Initialize the linear observer on this last interval with density matrix $R_0=\sigma_\tau$ and reset its time coordinate to zero. Its trace is nonincreasing since $\operatorname{tr} M_{u,0}R=-2a^2\operatorname{tr}(Z^2 R)$. Thus the unnormalized target population is at most $\delta$ throughout the interval. Compare $R_s$ with $R_s^{\rm fr}=\exp(sM_{u_*,0})R_0$. The frozen positive trace-nonincreasing map contracts trace norm on Hermitian inputs by positive and negative decomposition. Variation of constants for the difference with source $-i(u-u_*)[H_1,R_s]$ gives
$$
 \|R_s-R_s^{\rm fr}\|_1\le2\|H_1\|K\delta s.
$$
Consequently $\operatorname{tr}(G_\ell R_0)\le\delta\ell+\|H_1\|K\delta\ell^2$, contradicting (9). This argument allows completely arbitrary earlier controls within the model and requires no constant part of the feedback law.

Now choose $0<\epsilon<\min(1-\delta,d_*^2/(2C))$. Use a constant positive record slope $v$ for the remaining time. For a normalized observer under this slope, direct differentiation gives
$$
 \dot x=u\operatorname{tr}(-i[P,H_1]\sigma)
   +2a v x(z_+-\operatorname{tr}(Z\sigma))
   -2a^2 x(z_+^2-\operatorname{tr}(Z^2\sigma)).
$$
The absolute value of the first term is at most $2h\|f\|_\infty\sqrt{x(1-x)}$ by block Cauchy–Schwarz. Thus on $[\delta,1-\epsilon]$ one has $\dot x\ge1$ whenever
$$
 2a v g\delta\epsilon\ \ge\ 1+h\|f\|_\infty+4a^2\|Z\|^2 .
$$
The observer reaches $x\ge1-\epsilon$ within one further time unit and stays there under that slope. Use the same total horizon $L=2\tau+\ell+1$ for all starting histories. By (8) the final delay interval has both error populations at most $C\epsilon<d_*^2/2$. The switch time is computed from the deterministic zero-record solution for the starting history. It is measurable since the solution depends continuously on that history on finite intervals by the same estimate as in §2 with the initial difference included, and the first hit is detected by a running maximum. It is fixed before the random trial. The path is an observation event, with no extra actuator.

By §2 a common record tube of radius $\eta>0$ about each such path suffices for $d_L\le d_*$. To see uniform positive probability, condition on the starting history and change measure over this finite horizon with density
$$
 D=\exp\left(-\int_0^L m(\rho_s)\,dW_s-\tfrac12\int_0^L m(\rho_s)^2\,ds\right).
$$
The integrand is bounded by $m_0=2a\|Z\|$, hence Girsanov's theorem makes $Y$ a Brownian motion under the new measure and $\mathbb E D^2\le e^{m_0^2 L}$ by the same exponential martingale with doubled integrand. By the Cameron–Martin formula the Brownian probability of the tube is at least $e^{-v^2 L/2}p_\eta$, where $p_\eta=\Pr(\sup_{[0,L]}|W|<\eta)>0$. Indeed the symmetric centered ball averages the exponential of the linear term to at least one. Cauchy–Schwarz returns the physical lower bound
$$
 \Pr(d_L\le d_*\mid\text{starting history})\ge
 p_\eta^2\exp(-(v^2+m_0^2)L)=:\pi_*>0 .
$$
The argument also applies from any stopping time. Repeating at multiples of $L$ bounds the probability of missing the neighborhood for $n$ trials by $(1-\pi_*)^n$. This gives recurrence with uniform exponential moments for a grid entrance time. The bound is qualitative in practical size.

## 4. Local delayed estimate including the boundary

Under the true innovations of (1), the absolute drift of $p$ is bounded by $2h|u|\sqrt{p(1-p)}$. Its diffusion coefficient is $-2a(1-p)(z_+-\operatorname{tr}Z\rho)$, with
$$
 g p\le z_+-\operatorname{tr}(Z\rho)\le 2\|Z\|p .
$$
Apply Itô's formula to $V^\varepsilon=\sqrt{p+\varepsilon}$ before $\zeta$. The drift is at most
$$
 h|u|-A\,\frac{p^2}{(p+\varepsilon)^{3/2}}
 \ \le\ b V_{t-\tau}-A V_t+2A\sqrt\varepsilon.
$$
Here (8) gives $|u|\le KC p_{t-\tau}$ and all delayed true populations up to exit are at most $r$. For the last error use $p^2/(p+\varepsilon)^{3/2}\ge\sqrt{p+\varepsilon}-2\varepsilon/\sqrt{p+\varepsilon}$. The stochastic coefficient is uniformly bounded, including near zero. This handles an exactly vanishing current error while an old control is still being used.

For the integral term $J_t=F_t-V_t$, differentiating the moving endpoints gives
$$
 \dot J_t=b e^{\lambda\tau}V_t-bV_{t-\tau}-\lambda J_t .
$$
In the stopped, exponentially weighted sum of $V^\varepsilon$ and $J$, the delayed contributions cancel. By (4) the remaining drift is at most $e^{\lambda t}(2A+\lambda)\sqrt\varepsilon$ before exit. Take conditional expectations on finite intervals and let $\varepsilon\downarrow0$ using uniform convergence. This proves the claimed supermartingale property. At a finite exit $V_\zeta=\sqrt r$. Monotone convergence for the exit term and the estimate on survival give (6).

For $t\ge\tau$ and $0<\theta<1$, a history estimate is
$$
 \mathbb E[d_t^\theta;\zeta>t]\le
 \frac{C^{\theta/2} F_0^\theta}{1-\theta}\,e^{-\theta\lambda(t-\tau)}.          \tag{10}
$$
Indeed on survival the history is bounded by $\sqrt C e^{-\lambda(t-\tau)}$ times the running maximum of the nonnegative stopped supermartingale. Its maximum has tail bounded by $\min(1,F_0/y)$ at level $y>0$. Integration gives (10). For $t<\tau$ the bound $d_t\le1$ suffices. In particular starting at $d_0\le d_*$, choose $d_*$ sufficiently small that
$$
 d_*<\sqrt r,\qquad
 \rho_*=\frac{d_*(1+b\tau e^{\lambda\tau})}{\sqrt r}<1.                        \tag{11}
$$
Then the exponentially weighted mass of a finite exit is at most $\rho_*$. Shrinking the initial neighborhood gives arbitrarily small probability of ever exiting the specified larger one.

## 5. Combining visits

Here are details to distinguish a stopped estimate from unconditional convergence. From a starting time $S_i$ look for the first grid success of §3, checking after $L,2L,\ldots$, and denote its time by $R_i$. Start with $S_1=0$. From $R_i$ run the local estimate until exit, and set $S_{i+1}$ to that exit time or infinity if there is no exit. The grid restarts at each $S_i$. These are stopping times with each finite cycle lasting at least $L$.

For small $\gamma>0$ the conditional moment of $e^{\gamma(R_i-S_i)}$ is at most
$$
 m_\gamma=\frac{\pi_* e^{\gamma L}}{1-(1-\pi_*)e^{\gamma L}},
$$
by geometric domination. It tends to one as $\gamma\downarrow0$. Choose $0<\gamma\le\theta\lambda$ with $m_\gamma\rho_*<1$. At each $R_i$ use (6),(11) for the failed visit. Iteration gives
$$
 \mathbb E[e^{\gamma S_i};S_i<\infty]\le(m_\gamma\rho_*)^{i-1},\quad
 \mathbb E[e^{\gamma R_i};R_i<\infty]\le m_\gamma(m_\gamma\rho_*)^{i-1}.
$$
On $S_i\le t<R_i$ the error power is at most $e^{\gamma(R_i-t)}$. On $R_i\le t<S_{i+1}$ its contribution conditional on entrance is bounded by $c e^{-\gamma(t-R_i)}$ from (10) and the bound one for the first delay, with $c$ independent of the entrance. Summing yields the asserted global exponential estimate with $D=(1+c)m_\gamma/(1-m_\gamma\rho_*)$. Almost surely some visit never exits. The corresponding nonnegative supermartingale has a finite running maximum almost surely, so $d_t$ then tends to zero. Neither the observation tube nor the Lyapunov estimate requires control of a global history functional.

## 6. A qubit with explicit margins

Take $Z=\operatorname{diag}(1,-1)$, $P$ its upper-level projection, $H_0=0$, $H_1=\sigma_y/2$ with $\sigma_y$ the Pauli matrix, and $a=\kappa=1$. Set
$$
 C=2,\quad \delta=1/64,\quad f(s)=2\pi s,\quad \ell=1.
$$
Thus $K=2\pi$. At zero record and frozen drive $u_*=2\pi$ the unnormalized solution is $e^{-2t}U_t R_0 U_t^*$ with $U_t=\exp(-i\pi t\sigma_y)$. Over $[0,1]$ the unweighted mean of $U_t^*P U_t$ equals $I/2$ by direct rotation. Hence $G_1\ge e^{-2}I/2>(1+\pi)I/64$, which verifies (9) using $\|H_1\|=1/2$. In particular the test covers an initial pair exactly at the opposite pole. At zero drive that pole would be absorbing and the Gramian would be singular.

Take $r=1/64$, $\lambda=1/4$ and any $0<\tau\le2$. Then $h=1/2$, $g=2$, $A=2(63/64)^2$, $b=\pi/4$. We have $\lambda+b e^{\lambda\tau}<A$ and (11) holds with $d_*=1/128$. Elementary rational bounds are reproduced in [check.py](check.py). For example $\epsilon=2^{-17}$ and $v=2^{25}$ suffice for the deterministic record construction of §3 with this $d_*$. This large slope proves accessibility and gives no practical bound on the waiting time. The actual feedback is linear and remains active arbitrarily close to the target. The example permits, for instance, constant initial histories with $\sigma=\operatorname{diag}(1/2,1/2)$ and $\rho=\operatorname{diag}(2/3,1/3)$, taking $c=2/3$ in (2). The same gain and local exponent apply throughout the displayed delay range. The global rate obtained by recurrence can be much smaller.

## 7. Scope and sources

[Liang, Zhang, Guo and Dong, §7.2](https://arxiv.org/abs/2609.06111) describe the information-path question of combining recurrence with local delay stability. [Kashima and Yamamoto](https://arxiv.org/abs/0709.1339) give delay-dependent stability tests and treat spin control. In the present criterion the matrix exponential is evaluated for an unnormalized observer at a prescribed record. It certifies a possible excursion under the actual delayed law. The separate weighted functional is used only near the target and the visits are combined probabilistically. The stochastic tools used above are the ordinary finite-horizon Itô, Girsanov, Cameron–Martin and nonnegative supermartingale maximal inequalities.

These are sufficient conditions. The calculation does not treat arbitrary measurement channels, an observer with a different plant model, or arbitrary mutually singular initial estimates. The conclusion for a degenerate target concerns the face of states supported on it. There is no claim of convergence to a selected pure state inside that face or of an optimal delay margin.
