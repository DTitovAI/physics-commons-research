# How much of a future energy band is determined by an exact covariance history?

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
A partial result for [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). AI-assisted work. The restricted theorem below is intended for mathematical review.

The [companion theorem](threshold.md) gives a matching positive regime. It provides a finite-order reconstruction and an exact criterion on permitted moment growth for this layered class.

## 1. The observation and the result

Consider smooth, unforced, incompressible Navier–Stokes velocity fields with viscosity $\nu>0$. First use normalized Haar measure on the $2\pi$-periodic three-torus. The statistics below are ensemble expectations, with an independent uniform spatial translation included. Each realization has zero space mean. The observation includes

* the full tensor $\mathbb E[u_i(t,X)u_j(s,Y)]$ for every pair of positions and all $t,s\in[0,1]$,
* even the corresponding three-velocity moments for all positions, component choices and times in that interval,
* all polynomial velocity moments of all orders and at arbitrary points at the initial time, and the initial one-point probability law.

In particular this gives the entire history on $[0,1]$ of the energy spectrum, the equal-time covariance, and the mean cubic transfer between scales. Spatial derivatives of the stated moments are also known. A correlation is an expectation of a product. The observation does not specify the joint probability law of a field at multiple points.

In a layered class with first component a shear in $z$ and second component $\operatorname{Re}(e^{ix}f(t,z))$, the target is

$$
 S(T)=\mathbb E|\langle f(T,\cdot)\rangle_z|^2,\qquad T>1.
$$

The two modes with wave vectors $\pm e_x$ carry kinetic energy per unit volume $S(T)/4$ under the convention $|u|^2/2$. With $|f(0,z)|\le1$, the entire initial transverse energy is at most $1/4$.

**Theorem.** For every fixed $T>1$ and $0<\delta<\pi/4$ there are two such ensembles with identical observation at each common viscosity. With $b=2(T-1)$ they satisfy

$$
 S_+(T)-S_-(T)\ \ge\
 (1-4\delta/\pi)^2-2\nu T-\frac{16T}{3\pi b}\sqrt{2\nu T}. \tag{1}
$$

Both ensemble laws of the initial data are independent of viscosity. Every realization is smooth and all polynomial moments of each fixed smooth norm on each finite interval are finite. The shear amplitude has unbounded support. A homogeneous isotropic version on $\mathbb R^3$ with a continuous radial energy spectrum is given in §6.

For $T=3/2$, $\delta=1/1000$ and $0<\nu\le10^{-6}$, the right side exceeds $0.99$. One ensemble then has $S_+>0.99$ and the other $S_-<0.01$. This percentage concerns a specified transverse energy scale. The common energy in the driving shear is separate.

**Sharp prediction limit.** Let $\mathcal R_\nu(T)$ be the infimum over all rules using the observation and the viscosity of the worst absolute error in $S(T)$ over the smooth layered class just specified, with a heat-evolving periodic shear, transverse first harmonic in $x$, and $|f(0,z)|\le1$. Then

$$
 \lim_{\nu\downarrow0}\mathcal R_\nu(T)=\tfrac12.
$$

Indeed $0\le S\le1$ by the representation below, so the constant prediction $1/2$ suffices. Equal observations force a common prediction, whose larger error is at least half the gap. Take the lower limit in (1) at fixed $\delta$, then send $\delta$ to zero. In energy units the sharp limit is $1/8$. The same lower bound holds for randomized rules in expected absolute error, by the triangle inequality. The order of limits only concerns sharpness. A fixed pair already gives a nonvanishing error at arbitrarily large Reynolds number, with fixed initial velocity and length scales.

## 2. A smooth shear and two initial phases

Write $P_s=e^{s\partial_z^2}$ for heat flow on the circle. Let $\eta_\delta$ be a nonnegative, even, smooth probability kernel supported in $[-\delta,\delta]$, with convolution using ordinary integration of total kernel mass one. Define

$$
 h=\eta_\delta * \operatorname{sign}(\sin z),\quad
 p=\eta_\delta * {\bf1}_{(2\delta,\pi-2\delta)},\quad q(z)=p(z-\pi).
$$

Thus $h$ has mean zero, $|h|\le1$, total variation at most 4, and equals $1$ on the support of $p$ and $-1$ on that of $q$. These supports are disjoint, $0\le p+q\le1$, and $\langle p\rangle=\langle q\rangle=m=(1-4\delta/\pi)/2$.

For the common random shear amplitude $A$ we need a characteristic function $\beta(s)=\mathbb E e^{-isA}$ which vanishes for $|s|\ge b$, is nonnegative, and is $4/(3b)$-Lipschitz. To construct it, convolve the indicator of $[-7/16,7/16]$ on the line with a nonnegative smooth even probability bump supported in $[-1/16,1/16]$, obtaining $g$. Then $g=1$ on $[-3/8,3/8]$, $0\le g\le1$ and its support lies in $[-1/2,1/2]$. Use

$$
 \rho_0(a)=\frac{|\widehat g(a)|^2}{2\pi\int g^2},\qquad
 \widehat g(a)=\int e^{-iar}g(r)\,dr,\qquad A=A_0/b,\quad A_0\sim\rho_0.
$$

Plancherel gives $\beta(s)=\int g(r)g(r+s/b)\,dr/\int g^2$. Its derivative bound follows because $\int g^2\ge3/4$ and the positive and negative parts of $g'$ each have mass one. This is a smooth compactly supported autocorrelation, flat at the boundary. The density is Schwartz. In particular, for every integer $j\ge0$,

$$
 \mathbb E[A^j e^{-isA}]=i^j\beta^{(j)}(s)=0\qquad (|s|\ge b). \tag{2}
$$

A nonzero exponential moment of $|A|$ would make $\beta$ analytic in a strip and is impossible here.

The two initial profiles indexed by $\epsilon\in\{+1,-1\}$ are

$$
 f_\epsilon(0,z)=p(z)e^{iTA}+\epsilon q(z)e^{-iTA}.
$$

Their moduli coincide for every $A$. At a fixed point the independent uniform translation of $x$ erases the transverse phase. Conditional on $A$ and the $z$-translation, the full initial one-point laws therefore agree. This argument alone does not give the two-time assertion.

## 3. Exact evolution

Before the common translation the velocity is

$$
 u_\epsilon(t,x,y,z)=
 \big(A(P_{\nu t}h)(z),\,\operatorname{Re}(e^{ix} f_\epsilon(t,z)),\,0\big).
$$

Its divergence vanishes. Only the shear multiplying the $x$-derivative of the second component contributes to advection. The equations with constant pressure reduce exactly to

$$
 \partial_t f=\nu(\partial_z^2-1)f-iA(P_{\nu t}h)f. \tag{3}
$$

This is the layered reduction used in [Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84). Here we vary the joint law of shear and initial phase.

For a given terminal point $z$ let $Z_s=z+\sqrt{2\nu}\,W_{t-s}$ modulo $2\pi$ for $0\le s\le t$, with $W$ standard one-dimensional Brownian motion. Put

$$
 I_t=\int_0^t(P_{\nu s}h)(Z_s)\,ds,\qquad |I_t|\le t.
$$

The solution is
$$
 f_\epsilon(t,z)=e^{-\nu t}\mathbb E_W\!\left[
  \big(p(Z_0)e^{iTA}+\epsilon q(Z_0)e^{-iTA}\big)e^{-iA I_t}
 \right]. \tag{4}
$$

For example, iterate the heat Duhamel formula in (3). At ordered times the transition densities are precisely those of the backward path. The exponential series is absolutely integrable at each fixed $A$ by $\exp(|A|t)$. Sum it **before** averaging over $A$. This gives (4), bounded by $e^{-\nu t}$. The representation differentiated in $z$ gives bounds polynomial in $|A|$ for every fixed derivative, since the paths are translates and the oscillatory factor has modulus one. The equation then gives the time derivatives, also at $0$ from the right. Smooth existence can equivalently be obtained by the heat iteration in each Sobolev space at fixed $A$. There is no use of general 3D regularity. The same modulus estimate holds for any smooth real shear in (3) with the corresponding real path integral.

## 4. Why the histories agree

Take a product of velocities at arbitrary spacetime points. A shear factor contributes a power of $A$ times a deterministic factor conditional on the translation. Expand each real transverse velocity into its two complex signs and use independent paths in (4) conditional on $A$ and the translation. The uniform common $x$-translation kills all terms unless their transverse signs $\tau_j=\pm1$ sum to zero. Use $+1$ for the unconjugated factor.

Only terms with an odd number of $q$ choices can distinguish the signs $\epsilon$. In such a term $k=\sum_{j\text{ choosing }q}\tau_j$ is an odd integer. The residual frequency multiplying $-iA$ is

$$
 2Tk+\sum_{j\text{ transverse}}\tau_j I_{t_j}.
$$

Its magnitude is at least $2T-\sum_{j\text{ transverse}}t_j$. Whenever that sum of times is at most 2, (2) annihilates the term, including all shear powers. All averages can be interchanged by the polynomial moment bounds. This proves equality of all the observations. In particular a triple has at most two surviving transverse factors. At time zero there is no limit on the order. Spatial derivatives follow by differentiating the equal tensors. Time derivatives of the two-time tensors at the end of the observed interval agree too, by smoothness.

More generally, replacing $b$ by $2T-r>0$ hides every product whose total transverse observation time is at most $r$. Thus one can hide any fixed finite moment order through time 1 for sufficiently late $T$. We make no assertion of equality of every order throughout the entire history.

## 5. Why the future separates

Average (4) over its terminal point. Stationarity and reversibility of circle Brownian motion under uniform measure allow the path to be generated forward from $Y$ uniform, so $Z_s=Y+\sqrt{2\nu}\,W_s$. This also follows by reversing the product of symmetric heat kernels on a finite time partition. Use two independent copies with the same $A$. Subtract the squared complex means in the two ensembles. Only the two cross terms remain, and they give the exact identity

$$
 S_+(T)-S_-(T)=4e^{-2\nu T}
 \mathbb E\!\left[p(Y_1)q(Y_2)\beta(I_T^{(1)}-I_T^{(2)}-2T)\right]. \tag{5}
$$

At zero viscosity this is exactly $4m^2$, since $h=1$ on the first support and $h=-1$ on the second. At positive viscosity, write $D=I_T-T h(Y)$. With an auxiliary independent Brownian motion $W'$ the heat smoothing at time $s$ adds a displacement $\sqrt{2\nu}W'_s$ to $\sqrt{2\nu}W_s$. The sum has variance $2\nu T$. For the uniform initial coordinate, the elementary bounded-variation translation inequality is

$$
 \mathbb E_Y|h(Y+d)-h(Y)|\le \frac{4}{2\pi}|d|.
$$

Consequently $\mathbb E|D|\le (2T/\pi)\sqrt{2\nu T}$. On the support of the product in (5) its argument is $D_1-D_2$, and independence gives

$$
 \mathbb E[p(Y_1)q(Y_2)|D_1-D_2|]
 \le m\,\mathbb E[(p+q)(Y)|D|]\le \tfrac12\mathbb E|D|.
$$

Use the Lipschitz constant from §2, $\beta(0)=1$, $4m^2\le1$ and $1-e^{-2\nu T}\le2\nu T$ in (5). This proves (1). At $T=3/2$, $b=1$, use $\pi>3$ and $\sqrt{3}<7/4$ to bound the right side below by
$$
 (1-1/750)^2-3/10^6-(8/3)(7/4000)>99/100.
$$
The finite-viscosity separation is a strict inequality obtained without estimating an oscillatory integral numerically.

There is also a later transfer difference. Write $J$ for the mean nonlinear transfer into this mode pair in energy units as defined in [the companion](threshold.md). Its pair energy is $S/4$, so $\partial_t(S/4)=-2\nu(S/4)+J$. At $t=1$ the energies agree. Hence at $T=3/2$,
$$
 \int_1^{3/2} e^{-2\nu(3/2-t)}(J_+(t)-J_-(t))\,dt>99/400
$$
for the same parameters. At some intermediate time the difference exceeds $99/200$. Thus identical past mean transfers can precede unequal future ones.

## 6. Spatially homogeneous isotropic version

Lift to $\mathbb R^3$. Independently choose $\lambda$ with a smooth probability density supported inside $[1,11/10]$ and $Q$ Haar on $O(3)$. In dimensionless coordinates $\xi=\lambda Q^\top X+a$ with $a$ uniform on the torus, take (3)–(4) with $\nu'=\nu\lambda^2$, and **only in the physical first component** use the shear $A P_{\nu't}h/\lambda$. Rotate the velocity by $Q$. The spatial derivative contributes $\lambda$, so the advection coefficient in (3) is exactly $A P_{\nu't}h$. Diffusion contributes $\nu'$. Each realization solves the unforced equations at viscosity $\nu$.

The common shift and rotation give homogeneity and isotropy of the law, including reflections. All past equalities hold conditional on $\lambda,Q$ after translation averaging, and hence after mixing. Radial shell energy is the pushforward of the spatial Fourier energies (integrating over orientations), with half the trace convention. The band $1\le |k|\le11/10$ contains the shear fundamental and only the zero $z$-harmonic of the transverse mode. The other possible lengths start at $\sqrt2$ before dilation. The shear contribution is identical and can be supplied to a predictor. The absolute difference in band energies is exactly the average of (5) divided by four. For $\nu\le8\cdot10^{-7}$ the same $0.99/4$ lower bound applies since $\nu'\le10^{-6}$. Dilation gives a continuous radial density. On a bounded interval only finitely many undilated lengths enter and their mean energies depend continuously on $\lambda$ by (4) and dominated convergence. The normalized prediction limit likewise holds for the transverse band after subtraction of the known common shear energy.

These are mixtures of periodic realizations with finite mean energy per unit volume. They are nonergodic under spatial translations. For example the spatial mean of initial kinetic energy depends on $A^2/\lambda^2$, a nonconstant invariant. The examples have no claim to represent a developed, stationary turbulent cascade.

## 7. Information and stability

The lower bound uses an oscillatory dependence on an unbounded amplitude. There is no paradox of distinct smooth solutions from the same data. The two laws differ in their nonpolynomial phase information. For instance before rotation the sign can be read from the relative initial phases on the two plateaus if the shear amplitude and the spatial registration are given.

For a bounded-amplitude comparison condition both ensembles on $|A|\le M$. Every single realization now has bounded smooth norms uniformly on a fixed time interval at fixed $M,\delta,T$. For every fixed finite order the entire observed moment histories converge uniformly to the common ones as $M\to\infty$. Indeed a product with $j$ shear factors is bounded by $(1+|A|)^j$ and the discarded tail has superpolynomial decay. Equation (5), or direct bounded convergence of the target, gives the original separation in the limit. Thus uniform stability in any fixed finite list of those history sup norms fails over the union of such bounded classes, even with a common bound on each fixed polynomial moment for large $M$. Exact equality at a fixed amplitude cutoff is not claimed.

A restricted positive statement follows at the level of information. Fix the shear law, $p,q,h,T$ and allow a sign with conditional mean $m_0(A)\in[-1,1]$. Let $\rho$ denote the law of $A$. Every real scalar observation in §1 has the form $c_i+\int m_0 k_i\,d\rho$, by conditioning on $A$ and averaging the two sign choices. All $k_i$ are in $L^1(\rho)$ and the constants are known. Unchanged one-point laws add no constraint. Write the target as $c+\int m_0 k\,d\rho$. The exact minimax absolute prediction error over this family is
$$
 \operatorname{dist}_{L^1(\rho)}\big(k,\overline{\operatorname{span}}\{k_i\}\big).
$$
Indeed any finite linear combination of observations, corrected for its constant part, gives the corresponding upper bound. Hahn–Banach and $L^1$ duality give a norm-at-most-one real annihilator $m_0$ pairing with $k$ to that distance. The sign laws with conditional means $\pm m_0$ have identical data, giving the converse for arbitrary predictors. This is a description of precisely what is missing for a specified family of priors. It does not provide a general predictive closure.

## 8. Sources and limits

* [Kármán and Howarth (1938)](https://www.ams.jhu.edu/~eyink/Turbulence/classics/KarmanHowarth38.pdf) and [Zambrano and Duraisamy](https://arxiv.org/abs/2511.00669) give background on the correlation hierarchy and two-point closures. [Frewer](https://arxiv.org/abs/1508.06962) discusses nonuniqueness for forward-recursive moment equations.
* The layered passive component is classical. See [Biferale, Buzzicotti and Linkmann](https://arxiv.org/abs/1706.02371). The direct starting point here is [Evan Schöpke's pinned PC-714 proof](https://github.com/gaiapunk/ATUF-Public/blob/86ce489847255b088711f3c770f0f15e995ac6bb/research/openrsi/pc-714/research/OpenRSI-PC-714.md). It gives matching initial tensors with unequal first derivatives, plus an isotropic lift. This paper uses that same reduction and instead matches the entire observed time square, including all initial polynomial moments.
* For phase loss, reversal and transfer see [Fang et al.](https://arxiv.org/abs/1112.0659) and [Zhao, Zhou and Zhang](https://arxiv.org/abs/2610.07449). The latter preserve same-mode two-time data by phase transformations. Here both histories are generated by exact viscous evolution and subsequently separate. No broad priority for phase cancellation, Fourier gaps, moment indeterminacy or statistical nonuniqueness is claimed.
* The conclusion restricts universal prediction from the specified correlations, including rules with memory. The companion theorem identifies a positive regime with a growth bound and higher initial moments. Reductions for a prescribed developed turbulent regime or general Reynolds stresses remain open. The combined result is partial for PC-714.
