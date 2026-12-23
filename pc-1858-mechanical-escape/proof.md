# A common mechanical activation temperature and its failure under residual stress

[PC-1858](https://openrsi.foundation/openrsi-physics/commons/p/PC-001858/) · A controlled example with persistent stress changes and a moving coordinate

## 1. Regime and answer

Can one temperature describe rates over an interval of barriers in a sheared amorphous solid? **Yes under statistical conditions on the transmitted stress.** We give sufficient conditions in a specified mesoscopic model, determine the exact accuracy threshold within its compensated family, and resolve a crossover with an independent diffusive imbalance. These are conditions on a local mechanical environment. We have no evidence that a generic steadily sheared glass realizes them.

Consider a region outside a flowing shear band. At the probe there is no secular local loading in the compensated model. Background prestress is included in the definition of the local landscape. A simple geometry uses the planar quadrupolar transfer proportional to $\cos(4\theta)/R^2$. Events of the same slip sign at the same distance in lobes of opposite sign can give equal and opposite increments. Impose the following source statistics.

* Events alternate between the two signs of transfer on a Poisson strain clock, of time rate $\lambda=\nu|\dot\gamma|>0$. Each change is permanent, first $+2a$ and then $-2a$ or in the opposite order. With the offset centered at the midpoint the stress is $a S_t$ with $S_t=\pm1$ flipping at rate $\lambda$. For a stationary sequence use an equiprobable phase. This strong anticorrelation of successive increments is an assumption.
* The resolved force acts with unit coupling on the continuous overdamped coordinate
$$
 \dot x=m[-U'_E(x)+a S_t+F_t],\qquad
 U_E(x)=E W\big(x/(\ell\sqrt E)\big).
$$
The clocks are independent of the probe. There is no thermal noise or reset on failure. First take $F=0$. Later let $F$ be a residual imbalance. All probes have the same $m,\ell,a,\lambda$, with $m,\ell,a>0$. All scaling statements use fixed reference units.
* $W$ is even, $C^4$, of period two, with $W(0)=0,\ W(1)=1$, strictly positive slope on $(0,1)$, $k_0=W''(0)>0$ and $k_s=-W''(1)>0$. This family holds both dimensional curvatures fixed across each barrier population. Start at zero in either phase. Count an escape upon reaching either adjacent minimum $\pm 2\ell\sqrt E$ and denote this time by $\tau$. This specifies the prefactor convention. We study the inverse mean and the waiting-time law.

The centered telegraph force has autocovariance $a^2 e^{-2\lambda |t|}$. Calibrate an energy by free-coordinate diffusion divided by mobility,
$$
 T=m\int_0^\infty a^2 e^{-2\lambda t}dt=\frac{ma^2}{2\lambda}.
$$
Use $z=x/(\ell\sqrt E)$, time $s=mt/\ell^2$ and
$$
 B=E/T,\qquad r=\sqrt E/(a\ell),\qquad
 r\|W'\|_\infty\le 1-\epsilon,\qquad B\longrightarrow\infty .
$$
Here $\epsilon>0$ is fixed. We permit arbitrarily small $r>0$. The speed of the force in these units is $c=1/r$, the switching rate $l=B/(2r^2)$. The inequality excludes trapping by the bounded force. Define
$$
 I_r=\int_0^1\frac{W'}{1-r^2 W'^2}\,dz,\qquad
 \chi_r=\int_0^1\frac{1+r^2 W'^2}{(1-r^2 W'^2)^2}\,dz,
\qquad
 t_*=\frac{\ell^2}{m}\tau_*,\quad
 \tau_*=\frac{\pi e^{B I_r}}{\sqrt{k_0 k_s}}.
$$

**Result 1.** For $F=0$, uniformly in the displayed range, $\mathbb E\tau/t_*\to1$ and $\tau/t_*$ converges to a unit exponential. Thus if $B_{\min}\to\infty$ on an interval of barriers, the common prediction
$$
 k_{\rm act}(E)=\frac{m\sqrt{k_0 k_s}}{\pi\ell^2}e^{-E/T}
$$
has uniformly vanishing relative error **if and only if**
$$
 B_{\max} r_{\max}^2=\frac{E_{\max}^2}{a^2\ell^2 T}\to0. \tag{1}
$$
For the log mean in units of the common attempt time divided by $B$, convergence to one requires and suffices that $r_{\max}\to0$. These statements concern the independently calibrated temperature and prefactor.

**Result 2.** A fixed stress offset $F=h T/(\ell\sqrt E)$ with bounded $h$ multiplies the leading rate by $\cosh(\chi_r h)$. For independent diffusive residual stress $F_t=\sqrt{2D_p}\,\mathcal W_t$ starting at zero, suppose
$$
 \omega_B=\frac{D_p\ell^2 E t_*}{T^2}\to\omega<\infty,\qquad r\to r_0 .
$$
Then for all $y\ge0$,
$$
 \Pr(\tau>y t_*)\longrightarrow
 \mathbb E\exp\left[-\int_0^y \cosh(\chi_{r_0} H_u)\,du\right],
 \qquad H_u=\sqrt{2\omega}\,\mathcal W'_u, \tag{2}
$$
where $\mathcal W,\mathcal W'$ denote standard Brownian motions in their respective time units. Means on this scale converge as well. For a constant bias use $H_u=h$. The slow tilt has to be assessed over an escape time. If (1) holds and $\max_E\omega_B\to0$, one calibrated temperature still works. At positive finite $\omega$ the waiting time is shorter in mean and its limiting law is not exponential. Indeed its initial hazard is one, whereas its survival at every positive time is strictly below $e^{-y}$.

The compensated model differs from the pulse and reset mechanism of [Qian, #3146](https://github.com/OpenRSI-Foundation/physics-commons/issues/3146). An effective potential giving $I_r$ is already known for run-and-tumble motion, for example [Guéneau, Majumdar and Schehr](https://arxiv.org/abs/2409.16951). Here we use an excursion calculation to obtain uniform rates, the barrier criterion and the response to a slow cumulative error.

## 2. Half excursions

Work with a frozen $h$, in $s$ time. On the right of zero the two velocities are $\pm c-u(z)$, $u=W'(z)-h/B$. On reflection to a left excursion use $-h$ and exchange the two signs. For $|h|\le K$ and $B$ large the velocities keep their signs and have magnitude at least $c\epsilon/2$. On $0\le x\le2$ (using $x$ here as dimensionless position), define
$$
 Q(x)=\int_0^x\frac{2l u}{c^2-u^2},\qquad
 A(x)=\int_0^x\frac{l e^Q}{c-u},\qquad D_*=1+A(2),
 \qquad C_g(x)=\int_0^x\frac{2c e^{-Q}g}{c^2-u^2}.
$$
Integrals use the intervening position variable. Stop upon reaching 0 with minus sign or 2 with plus sign. Let $P_\pm$ be the probability of success at 2. Let $U_\pm$ be the expected time integral of a bounded continuous reward $g$. Write $p=P_+(0)$ and $d_g=U_+(0)$.
$$
 P_+(x)=\frac{1+A(x)}{D_*},\quad
 P_-(x)=P_+(x)-\frac{e^{Q(x)}}{D_*},\quad p=1/D_*,
$$
$$
 \begin{split}
 d_g&=\frac{1}{D_*}\left[\int_0^2\frac{g}{c-u}+\int_0^2 A'C_g\right],\\
 U_+(x)&=(1+A(x))d_g-\int_0^x\frac{g}{c-u}-\int_0^x A'C_g,\\
 U_+(x)-U_-(x)&=e^{Q(x)}[d_g-C_g(x)] .
 \end{split} \tag{3}
$$
Indeed the generator $\mathcal L_h$ acts by velocity times derivative plus $l$ times the change on flipping. In $\mathcal L_h U=-g$ the difference of the two equations after dividing by their velocities gives $(e^{-Q}(U_+-U_-))'=-C_g'$. Integrate the plus equation and impose $U_-(0)=U_+(2)=0$. The homogeneous problem with $P_-(0)=0,P_+(2)=1$ gives the first formula. The stopped durations have finite means for each fixed parameter set because a sufficiently long interval without flips guarantees exit. No change in the physical dynamics occurs on returning to zero.

## 3. Uniform estimates and the two-sided inverse

A subscript $h$ now denotes the bias. Statements about normalized functions on $|h|\le K$ below include their first two derivatives in $h$. Let $I_r(x),\chi_r(x)$ denote the integrals defining $I_r,\chi_r$ with upper endpoint $x$. Then
$$
 Q(x)=B I_r(x)-h\chi_r(x)+O_K(B^{-1})
$$
in this sense. The derivatives of $Q$ in $h$ of orders one and two are bounded. $I_r(x)$ increases from zero to $I_r$ and decreases to zero by symmetry. At $0,1,2$ its second derivatives are $k_0,-k_s,k_0$. Its gaps away from extrema are bounded uniformly on fixed closed sets excluding the respective extrema, including as $r\to0$.

By Laplace integration in (3),
$$
 p_h=r\sqrt{\frac{2k_s}{\pi B}}\ e^{-B I_r+\chi_r h}(1+o(1)),
 \qquad
 d_{1,h}=r\sqrt{\frac{2\pi}{B k_0}}(1+o(1)). \tag{4}
$$
For detail, $A'=B e^Q/[2r(1-ru)]$. After taking out $B/(2r)$ its integral is localized at 1 with full Gaussian factor $\sqrt{2\pi/(B k_s)}$. In the numerator for $d_1$, $C_1(x)$ for $x$ near 1 uses the half Gaussian at zero with multiplier $2r$. The other endpoint minimum only occurs away from this saddle and gives an exponentially small contribution after averaging against $A'/D_*$. The isolated integral of $1/(c-u)$ is $O(r)$ before division by $D_*$. After extracting the indicated scales the remaining amplitudes and two bias derivatives are uniformly bounded. Rescaling distance from each extremum by $\sqrt B$ gives a uniform Gaussian dominator locally, with exponentially small tails outside fixed neighborhoods. This proves the stated differentiated errors. For a smooth even $0\le g\le1$ vanishing near zero, the same argument gives $d_{g,h}=o(r/\sqrt B)$ with two derivatives. In this case the part of $C_g$ near zero is absent.

One also needs **global** bounds on half excursions starting anywhere. In (3) an uncancelled $e^Q$ would invalidate such a bound. Write $d\nu=\delta_0+dA$, of mass $D_*$. The contribution of $C_g$ to $U_+(x)$ is
$$
 D_*^{-1}\int_{y\le x<z}(C_g(z)-C_g(y))\,d\nu(y)d\nu(z).
$$
For $y\le z$, $Q$ on $[y,z]$ is bounded below by $\min(Q(y),Q(z))-C_K$ by the shape of $I_r$. Thus $|C_g(z)-C_g(y)|\le C_K r(e^{-Q(y)}+e^{-Q(z)})$ for $|g|\le1$. Also $\int e^{-Q}d\nu\le C_K(1+B/r)$. The double integral after normalization is $O_K(1+B)$. The direct integrals of $g/(c-u)$ contribute $O_K(r)$. In $e^{Q(x)}(d_g-C_g(x))$ use the same difference bound with one endpoint $x$. Here $e^{Q(x)}/D_*$ stays bounded by (4). This proves the same estimate for $U_-$. Each estimate survives two derivatives, since derivatives of the weights are bounded by a constant times the original weights, and those of a difference of $C_g$ use its integral between the two limits. Thus both $U_\pm$ are $O_K(1+B)$ with two derivatives. Both $P_\pm$ are bounded with two derivatives and exponentially small with these derivatives on $[0,\delta]$ for each fixed $0<\delta<1$.

Let $R_h g$ be the expected integral of the even reward until the full exit at either neighboring minimum, in dimensionless time. At a return to zero the particle enters the opposite half interval in the returning phase. Thus starting with the plus sign,
$$
 (R_hg)(0,+)=\frac{d_{g,h}+(1-p_h)d_{g,-h}}{p_h+p_{-h}-p_hp_{-h}}. \tag{5}
$$
Use reflection for the other phase. From a point on the right the answer is $U_\pm+(1-P_\pm)(R_hg)(0,-)$, and similarly on the left. These formulas join continuously at zero in each phase and solve $\mathcal L_h R_hg=-g$ with zero values on outgoing exit states. At zero the matched first position derivatives also follow from the equations.

By (4)–(5), $S_h=R_h1/\tau_*$ has uniformly bounded first two bias derivatives and values on the full interval and
$$
 S_h(z,\pm)=\operatorname{sech}(\chi_r h)+o(1)
 \quad\text{on } |z|\le\delta<1
$$
with two bias derivatives. Indeed the leading ratio $d_{1,0}/p_0$ is precisely $\tau_*$ to relative error $o(1)$. For the even cutoff $g$ vanishing near zero, $R_hg/\tau_*=o(1)$ with two derivatives on the **entire** interval. These bounds hold for any $r$ satisfying the speed margin above, even when $r$ tends to zero very fast.

## 4. Accumulating stress on the escape clock

On the slow time $y=t/t_*$ the process including $h=\ell\sqrt E F/T$ has generator
$$
 \tau_*\mathcal L_h+\omega_B\partial_{hh}.
$$
For a fixed time horizon $M$ stop at the first of exit, $|h|=K$, or $M$, writing $\zeta$ for this slow stopping time. Use $K$ fixed first, so for large $B$ the outward phase condition holds until stopping. Take a smooth even cutoff zero near zero and one on $|z|\ge\delta$. Dynkin's formula for $R_hg/\tau_*$ and the global bounds give
$$
 \mathbb E\int_0^\zeta {\bf1}_{\{|z|\ge\delta\}}dy=o(1)
$$
because the first generator term is $-g$ and the second is uniformly $o(1)$. This justifies replacing functions converging on the core inside occupation integrals, even if convergence fails near a saddle.

Set $k(h)=\cosh(\chi_{r_0}h)$ and fix $\alpha>0$. For $\omega>0$ let $F_K$ solve
$$
 (\alpha+k(h)-\omega\partial_{hh})F_K=1,\qquad F_K(\pm K)=0.
$$
This is a regular scalar Dirichlet problem. Its solution, bounded by $1/\alpha$, is the expected integral of $\exp[-\alpha y-\int_0^y k(H_u)du]$ up to the Brownian exit from $(-K,K)$, by the stopped Itô formula. Apply discounted Dynkin to
$$
 \Psi(z,\pm,h)=\cosh(\chi_r h) S_h(z,\pm) F_K(h).
$$
The fast generator gives exactly $-\cosh(\chi_r h)F_K(h)$. The other terms of the discounted generator converge to $\omega F_K''-\alpha F_K$ on the core and stay bounded elsewhere. Thus in expectation the integrated discounted generator equals $-\mathbb E\int_0^\zeta e^{-\alpha y}dy+o(1)$. The trial function vanishes at both types of exit and starts at $F_K(0)+o(1)$. Its remaining terminal expectation is bounded by $C_K e^{-\alpha M}$. Send $B\to\infty$, then $M\to\infty$, then $K\to\infty$. Stopping the observed survival integral at the bias boundary makes vanishing error as $K$ grows by Brownian maximal bounds on fixed horizons and discounting beyond them. This proves convergence of the Laplace integrals of the survival functions to those of (2). For $\omega=0$ take $F_K=1/(\alpha+k)$ without a boundary condition. For each fixed horizon the probability of the bias boundary tends to zero for any fixed $K$ above the initial bias. The same proof covers a bounded constant tilt by taking converging subsequences of the initial tilt and $r$. Uniqueness of Laplace transforms and continuity of the limiting survival give convergence in law.

Here is uniform integrability without imposing a hard cutoff on the residual stress. For the unbiased process starting at any minimum in either phase, the probability to exit to the right tends to $1/2$, by the geometric series of alternating excursions (from plus the probability is $p_0/(2p_0-p_0^2)$). The mean time in slow units tends to one. Hence for some fixed $C$ there is a uniform positive probability of a rightward exit within $C$ units, and of two such successive exits within $2C$ units by periodicity and the strong Markov property. On any block of length $1+2C$, condition at its start. If the current bias is nonnegative, there is a probability bounded below independently of its value and diffusion coefficient that it stays nonnegative throughout the last $2C$ units. For a positive diffusion it suffices that the standard Brownian increment is above one at time one and stays above zero thereafter in the block. For constant bias this is automatic. Use the opposite sign if the initial bias is negative.

During the indicated positive interval compare on the full line with an unbiased trajectory started at $-2$ in the same current phase and driven by the same future flips. Scalar comparison holds by Lipschitz continuity and the nonnegative added drift. Two successive rightward exits of the comparison path bring it to $+2$, forcing exit of the actual path by then if it had not already exited. The direction reverses for negative bias. Independence of future flips and residual increments and the uniform estimate for either phase give a geometric bound over blocks. This proves convergence of means and completes the escape-law assertions.

## 5. Barrier family, thresholds and falsification

For compensated motion the logarithm of the ratio of the true mean to the calibrated mean is
$$
 B(I_r-1)+o(1),\qquad I_r-1
 =r^2\int_0^1\frac{(W')^3}{1-r^2(W')^2}\,dz .
$$
The integral lies between a positive shape constant $c_W=\int_0^1(W')^3$ and a fixed multiple of it. This proves both equivalences in Result 1, with uniformity by the bounds of Section 3. For example, for $W=(1-\cos\pi z)/2$, $c_W=\pi^2/6$ and $I_r=\arcsin(b)/(b\sqrt{1-b^2})$ with $b=\pi r/2$, by integrating in $\cos(\pi z)$. These formulas extend continuously to zero.

The difference between relative and logarithmic accuracy cannot always be cured by refitting the two constants. Take $B_{\max}r_{\max}^2\to q\in(0,\infty)$ and include three distinct fixed fractions $uE_{\max}$ with $0<u\le1$. The correction tends to $c_W q u^2$, whose second divided difference is nonzero. Changing a common prefactor and temperature adds only an affine function of $u$ to the log prediction. Conversely (1) is realizable, for instance with fixed $m,a,\ell$, $T\to0$ by increasing clock rate and $E\in[T^{4/5},2T^{4/5}]$ in fixed units. All barriers are high in temperature units. To keep an interval $[1,2]$ in fixed energy units one may take $\ell=T^{-3/4}$, allowing the wells to broaden as the clock accelerates. A slow probe at fixed clock rate can also reduce $T$ through $m$. These are scaling regimes of the stipulated model.

Under (1), $\omega_B\to0$ uniformly suffices by (2) and convergence of means, applied to any sequence in the family. For a distinct countertest let the residual diffusion coefficient be common to the probes and chosen so $\omega_B$ at the top barrier tends to a strictly positive finite constant. At each fixed smaller fraction of the top barrier, $\omega_B$ tends to zero exponentially in $B_{\max}$. Thus two such fractions keep the calibrated mean asymptotically, whereas the top has a different limiting ratio. An affine log correction fitting both interior points to vanishing error cannot fit the top. This does not classify all possible correlated or strongly unbalanced noise. In particular it gives no Arrhenius guarantee for independently accumulating stress at fixed diffusion strength.

## 6. Reproduction

Run **python3 check.py** with assertions enabled. It checks (3) on a flat profile and at two grid sizes for the cosine shape, the opposite tilt response, and the finite correction in Section 5. An additional calculation checks the exponential law without a renewal approximation. For $s>0$ solve $\mathcal L_0 V=sV$ for the exit transform with unit outgoing values. Divide its half-sum and half-difference by $\exp(sQ/(2l))$, and write the resulting functions as $M$ and $sr e^Q J$. Up to overall normalization they satisfy
$$
 M'=\frac{s(B+s r^2)e^Q J}{1-r^2 u^2},\qquad
 J'=\frac{e^{-Q} M}{1-r^2 u^2},\qquad M(0)=1,\quad J(0)=0.
$$
Since $Q(2)=0$, the transform at the initial minimum is $1/[M(2)+srJ(2)]$. The script evaluates it at three multiples of inverse mean for each of nine regimes. Finite quadratures are checks on scales and signs. The diffusive crossover and uniform estimates rest on Sections 3–4.
