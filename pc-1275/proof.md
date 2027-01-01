# Conditional handedness retention and limits of two molecular coherence scans

**Revised scope.** Partial result for a two-state model. The bias and dephasing rate of 3-fluorobenzyl alcohol in the neon expansion remain undetermined. The pump phase sets the initial phase. No environmental control such as collision rate was varied, so the persistence conditions remain untested. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10682#issuecomment-8135702086).

Denis Titov · [Physics Commons PC-1275](https://openrsi.foundation/openrsi-physics/commons/p/PC-001275/)

## 1. Target and scope

Take the tunnelling pair in the $1_{01}$ rotational level of 3-fluorobenzyl alcohol, prepared by phase-controlled microwave paths in a neon expansion. Examine the field-free interval between pump and probe. The experiment of [Sun, Tikhonov and Schnell, pp. 5–11, particularly Fig. 4](https://arxiv.org/pdf/2412.06682v2#page=10) reports a 3 bar **backing** pressure, about $10^{-6}$ mbar chamber background and approximately 1 K rotational temperature. Neither pressure alone fixes a distinguishing collision rate in the interaction region. Use the independently determined splitting frequency quoted there, $\nu=0.818(12)$ MHz, hence $\Omega=2\pi\nu$ and $P=1/\nu\simeq1.223$ microseconds. Throughout, frequencies denoted by $\nu$ are in cycles per unit time.

We study this doublet under a specified noise law. We give a preparation rule, the entire time course, a test of retention **at all intervening times**, a uniform error bound for its slow approximation and a check against the measured complex coherences as the pump phase and delay vary. We also derive the minimum readout error required for near-perfect storage to be compatible with the scans, conditional on a gain bound. This last test can use an unknown, even singular, real-linear response.

The scans cover only about 1.06 tunnelling periods.

## 2. Preparation and prediction

Let $Z$ have eigenvectors $R,S$ with eigenvalues $+1,-1$. The reference parity is $X$, with eigenstates $|\pm\rangle=(|R\rangle\pm |S\rangle)/\sqrt2$. Use the usual Pauli $Y$ in the ordered well basis. Write $r=(x,y,z)$ for the Bloch vector. If $p_\pm$ are the parity populations, then

$$
x=p_+-p_-,\qquad C=z+i y=2\rho_{+-},\qquad P_R=(1+z)/2.
$$

Two path amplitudes $A_+,A_-$ into the selected pair give $C=2A_+A_-^*/Q$ and $x=(|A_+|^2-|A_-|^2)/Q$, conditional on arrival with $Q=|A_+|^2+|A_-|^2>0$. A single populated path prepares a parity eigenstate. Equal magnitudes with $\arg C=0,\pi$ prepare $R,S$ respectively. A balanced coherent pair in quadrature has equal well populations. In a mixture average the **unnormalized** matrices and divide by total accepted weight. Loss of phase coherence alone does not select a hand or a parity eigenstate. More generally an initial error tolerance $\epsilon$ for $R$ requires $\Re C\ge 1-2\epsilon$.

In the isolated resonant pathway approximation of Fig. 2a in Sun et al., start with $0_{00},+$. The first pulse splits the amplitude between this state and $1_{10},-$, the second transfers the latter to $1_{01},-$ and the third transfers the former to $1_{01},+$. With pulse areas $a_j$ a resonant rotation retains amplitude $\cos(a_j/2)$ and transfers magnitude $|\sin(a_j/2)|$. Thus the magnitudes in the pair are

$$
|A_+|=|\cos(a_1/2)\sin(a_3/2)|,\qquad
|A_-|=|\sin(a_1/2)\sin(a_2/2)|.
$$

Turning off the two-step or direct route with the other populated selects the respective remaining parity. Ideal $(\pi/2,\pi,\pi)$ balances them. With fixed other phases $\arg C=\theta-\phi_2$ in the convention of the paper's Eq. (2), absorbing the sine, signs and fixed phases in $\theta$. Calibrate the hand origin using a phase reference. A pump change of $\pi$ then interchanges the two hands. An unreferenced receiver cannot label absolute hand. In the actual experiment $f_3$ was optimized near $\pi/2$, and a counterpart cycle and ensemble averaging matter. No claim of a pure beam follows. For an imbalanced pair of visibility $V=|C|$ the best initial right probability is $(1+V)/2$. For example ideal isolated-path areas $(\pi/2,\pi,\pi/2)$ give $V=2\sqrt2/3$.

Model the isolated doublet in a dilute parity-symmetric bath by a constant signed weak energy difference $\hbar b=E_R-E_S$ and Markov pure dephasing at rate $\gamma\ge0$ in the **well** basis. A Poisson bath with rate $f$ and mean real coherence multiplier $\chi\in[-1,1]$ per collision gives $\gamma=f(1-\chi)$ by conditioning over an infinitesimal time. Neither inelastic transfer out of the pair nor thermal relaxation is included. Other static, hand-dependent energies would add to $b$. With $H/\hbar=(-\Omega X+bZ)/2$ take

$$
\dot\rho=-i[H/\hbar,\rho]+\frac{\gamma}{2}(Z\rho Z-\rho),\qquad
\dot r=Ar,\qquad A=\begin{pmatrix}-\gamma&-b&0\\b&-\gamma&\Omega\\0&-\Omega&0\end{pmatrix}. \tag{1}
$$

The commutator is the cross product with $(-\Omega,0,b)$. Dephasing damps $x,y$. For **every** preparation the prediction is $r(t)=M(t)r(0)$ with $M=e^{At}$ and the three readings above. For $b=\gamma=0$, $C(t)=C(0)e^{i\Omega t}$. If $b=0$ an initial parity eigenstate has $x=\pm e^{-\gamma t}, C=0$. A bias generates $\dot y(0)=\pm b$ from that state. The stationary energy axis of the isolated biased Hamiltonian is tilted from parity. For $x(0)=0$, reversing $b$ and $x$ together leaves the entire $C$ record invariant, so even ideal such scans cannot determine the sign of the weak shift.

For short times the error in $(y,z)$ relative to free rotation is bounded in Euclidean norm by

$$
(\gamma+|b x(0)|)t+b^2t^2/2. \tag{2}
$$

Indeed $d|r|^2/dt=-2\gamma(x^2+y^2)$, hence $M$ is a contraction. The first equation gives $|x(t)|\le |x(0)|+|b|t$. Integrate the forcing $b x-\gamma y$ in the rotating frame. For $x(0)=0$, $|b|\le0.1$ and $\gamma\le0.01$ per microsecond this gives at most 0.02145 at 1.3 microseconds. These rates illustrate sensitivity. Equation (2) bounds a Bloch vector error, not an angle near zero contrast.

## 3. Continuous retention and a time-uniform estimate

Start in $R$. Write $u(t)=M_{zz}(t)$ and fix $c=1-2\epsilon\in(0,1)$. The largest probability of the opposite hand up to $T$ is $p_*=(1-\min_{[0,T]}u)/2$. By linearity the answer is identical for $S$. Starting within Bloch distance $\delta$ of the designated hand changes any probability by at most $\delta/2$.

An exact test for $p_*\le\epsilon$ is to compare $u$ to $c$ at both endpoints and every interior zero of $y$. These functions are specified by (1), or for $\Re s>0$ by elimination,

$$
\widehat u(s)=\frac{(s+\gamma)^2+b^2}{s((s+\gamma)^2+b^2)+\Omega^2(s+\gamma)}. \tag{3}
$$

Indeed $u'=-\Omega y$, and $y$ is entire with $y'(0)=\Omega>0$. There are finitely many such zeros on a compact interval, including in repeated-root cases. This is an exact mathematical characterization. For strict margins a grid with covering radius $h$ gives a certified allowance $\Omega h$ on the minimum, plus evaluation error, by (1). The exponential series at a grid point has norm remainder at most $e^d d^{m+1}/(m+1)!$ after order $m$, $d=t\|A\|$. No finite-precision decision at an arbitrary equality is assumed.

**Uniform theorem.** Put $a=\sqrt{b^2+\gamma^2}>0$, $s_0=\Omega/a$, $\lambda=\gamma s_0^2$ and $E(t)=e^{-\lambda t}$. Then for every $t\ge0$

$$
|u(t)-E(t)|\le 2s_0^2(2-E(t)). \tag{4}
$$

For a threshold test let $R_c=\sqrt{1-c^2}$ and $B=\min(2s_0^2,s_0 R_c)$. The following implications are useful even close to pure detuning.

* $E(T)-B(2-E(T))>c$ suffices for retention.
* Retention requires $E(T)+B(2-E(T))\ge c$.
* An alternative sufficient condition is $(1-c)(a/\Omega)^2>\gamma T+R_c a/\Omega$.
* A necessary condition is $\Omega cT\le R_c(1+aT)$. For $\gamma>0$ also $\Omega cT\le R_c\sqrt{1+a^2T/(2\gamma)}$.

**Proof.** For $q=x+i y$ one has $q'=(-\gamma+i b)q+i\Omega u$. Since $r'(t)=M(t)Ae_z$ has norm at most $\Omega$, we have $a|q|\le |q'|+\Omega |u|\le2\Omega$. Define $v=\Omega(\gamma y+b x)/a^2$. Then $|v|\le s_0|q|$, and $\gamma y'+b x'=\gamma\Omega u-a^2 y$. Consequently $u'=-\lambda u+v'$ and $v(0)=0$. Integrating by parts gives

$$
u(t)=E(t)+v(t)-\lambda\int_0^t E(t-r)v(r)\,dr.
$$

The two error terms together cost at most $(2-E(t))\sup_{[0,t]}|v|$, proving (4). Up to and including a first hit of $c$, $|q|\le R_c$, giving $B$. The lower envelope decreases, so the strict lower test precludes a first hit. Under retention use the upper envelope at $T$. Direct integration before a first hit gives $1-u(t)\le\lambda T+s_0 R_c$, proving the alternative test.

Integrating the equation for $q$ yields $\Omega cT\le |q(T)|+a\int_0^T |q|\,dt$. Use $|q|\le R_c$, or apply Cauchy–Schwarz to the terminal and integral terms together using
$|q(T)|^2+2\gamma\int_0^T |q|^2\,dt=1-u(T)^2\le R_c^2$. This proves both necessary bounds.

For $T=NP$ with $N$ large and $s_0$ small, (4) locates $p_*$ within $2s_0^2$ of $(1-e^{-\lambda T})/2$, **uniformly in the horizon**. Thus the slow rate and the fast transient both matter. At fixed $\gamma>0$ the eventual limit is the maximally mixed state. Indeed any eigenvector with zero real part of its eigenvalue would have zero transverse components by dissipation, which is impossible for $\Omega>0$. Pure dephasing can preserve an already prepared hand for a long finite time without selecting a preferred hand in the long run.

### Two exact limits and a numerical target

For $\gamma=0$, rotation about the energy axis gives
$P_S(t)=\Omega^2\sin^2(\sqrt{\Omega^2+b^2}\,t/2)/(\Omega^2+b^2)$.
For $T\ge P/2$ this gives the exact threshold $|b|/\Omega\ge\sqrt{1/\epsilon-1}$. The case $a=0$ exhibits a complete swap at $P/2$ even though the initial hand returns after each period.

For $b=0$ put $h=\Omega t,\ r_d=\gamma/\Omega$. Here $u_{hh}+r_d u_h+u=0$, with initial values $1,0$. For $r_d>2$ let $F=r_d/2+\sqrt{r_d^2/4-1}$ and $L=1/F$. Then

$$
u(h)=\frac{e^{-Lh}-(L/F)e^{-Fh}}{1-L/F}.
$$

At $r_d=2$ use $(1+h)e^{-h}$. Below 2 the expression is
$e^{-r_d h/2}[\cos(kh)+(r_d/2k)\sin(kh)]$, $k=\sqrt{1-r_d^2/4}$.

For $T\ge P/2$ the exact storage threshold is the unique $r_d$ with first hit $u=c$ at $\Omega T$. To see this, while $u>0$, $w=y/u$ obeys $w_h=1-r_d w+w^2,\ w(0)=0$. It is strictly positive for $h>0$ up to the first zero of $u$. Increasing $r_d$ strictly decreases $w$ there by scalar comparison (subtract the equations and integrate the strictly signed forcing). Thus $u=\exp(-\int_0^h w)$ strictly increases at each positive time before the earlier zero. Each first hit of $c$ is transverse. It occurs at finite time for every finite rate by the formulas, and its time varies continuously and increases strictly from $\arccos c$ to infinity. This excludes a false threshold obtained by sampling a late recurrence.

At the nominal frequency, $T=100P=122.2494$ microseconds and $\epsilon=0.01$ give

* isolation, $|b|/(2\pi)\ge 8.1390$ MHz to the quoted rounding,
* zero bias, necessary $r_d\ge 30476.6$, sufficient $r_d>31425.9$ by the bounds, and actual threshold about $31100.708$, or $\gamma\simeq1.5985\cdot10^{11}$ per second.

The last number is a formal extrapolation in the two-state law. At such rates the isolated-pair and elastic approximations would themselves require justification. No such natural weak bias or experimentally accessible pressure is inferred. If independent scattering data give a constant $\chi<1$ in this law, divide the required $\gamma$ by $1-\chi$ to obtain the required Poisson rate.

## 4. Sensitivity to a phase convention

We used the measured plus markers in [Sun et al., Fig. 4](https://arxiv.org/pdf/2412.06682v2#page=10), without tracing the authors' lines. Each of two channels G and V (6385.55 and 6387.18 MHz) has fourteen delays $t_j=0.1j$ microseconds and twelve distinct plotted pump phases $\phi_j=j\pi/6$, starting at zero. We did not add a duplicate endpoint at $2\pi$. The experiment varies $\phi_2$ at zero delay and varies the delay at fixed pump settings. These are scans of the phase of a coherence via the two opposite listen cycles, not direct counts of hands. [points.csv](points.csv) and [digitize.py](digitize.py) give our coordinate estimates and extraction method. Only the plotted averages are available to this analysis.

**Phase diagnostic.** For a single ideal cycle the phase of $C$ advances by $\Omega t-\phi_2$ relative to a fixed origin. With the two opposite readouts the phases in G and V have coefficients $+1,-1$ on $\phi_2$ and $-1,+1$ on $\Omega t$. Use the plotted continuous phase branches. Fit separate affine slopes $m_G,m_V$ against the twelve pump settings. In a second, empirical calibration allow a constant local phase scale on each unwrapped channel, using the same scale for the time scan. This is an approximation over the observed interval. The unit-slope rule is the periodic physical reference. Use the zero-delay point of each time scan as its origin. For $j=1,\ldots,13$ the empirical shifts are

$$
\Delta\psi_i(t_j)=-m_i\,2\pi\nu t_j,\qquad
D(t_j)=\frac{\Delta\psi_V(t_j)-\Delta\psi_G(t_j)}2
=\frac{m_G-m_V}2\,2\pi\nu t_j. \tag{5}
$$

A phase drift common to the two receivers cancels in $D$. In the first comparison the origins are fixed at the first delay and the other thirteen delays are used for scoring. The sensitivity tests below also use the delay data to vary or fit the origin.

We find $m_G=1.0640,\ m_V=-1.0256$. With slopes constrained to their unit values and intercepts fitted, the pump $R^2$ values are 0.9858 and 0.9925. The table reports RMS errors **in radians** over the 13 nonzero delays in each case.

| Phase convention | G | V | Half difference |
|---|---:|---:|---:|
| Unit slopes | 0.225 | 0.323 | 0.184 |
| Pump slopes | 0.348 | 0.243 | 0.138 |
| Fixed initial phase | 4.081 | 4.350 | 4.213 |

The empirical rule is worse on G alone. Its largest absolute differential error is 0.293 rad. The flat comparator uses the same unwrapped branches. It is descriptive only, since a general storing model need not have constant receiver phases. Taking 0.806 and 0.830 MHz changes the differential empirical RMS to 0.129 and 0.172 rad. A separate diagnostic fit of the delays gives $-0.7791$ and $+0.8731$ cycles per microsecond, mean magnitude 0.8261 MHz, close to the authors' 0.827(15). The two single-channel frequencies differ appreciably, consistent with the caution in the paper about the other pump cycle. We do not ascribe the residuals to weak interactions.

**Sensitivity to the origin.** We withdraw the 0.138 rad comparison as prediction evidence. There is no physical basis established here for multiplying the delay frequency by the pump slope. The comparison uses delay zero as origin and the empirical rule is worse on G alone. For multiplier $k$ put $r_j=(\psi_{V,j}-\psi_{G,j})/2-k\Omega t_j$. For origin $i$ take the RMS of $r_j-r_i$ on the other thirteen points. Unit slope beats $k=(m_G-m_V)/2$ for ten of the fourteen choices. Using all fourteen points and fitting only the intercept gives $\mathrm{rms}(r_j-\bar r)=0.113$ rad at unit slope and $0.133$ rad at the pump slope. This is an in-sample diagnostic.

For sensitivity, four pixels of total effective vertical displacement including tick registration amount to at most 0.015 rad and 0.020 nV under our scales. A phase perturbation of 0.015 changes a pump slope by at most $0.015\sum|\phi_j-\bar\phi|/\sum(\phi_j-\bar\phi)^2<0.0073$ and any differential residual in (5) by less than 0.079 rad. This is a digitization allowance, not a confidence interval or an experimental noise bound.

## 5. A separate test of retention from the shapes of the two scans

The phase test alone does not preclude storage. An unknown readout angle can make an initially transverse input misleading. Here is a way to use **both** measured quadratures without estimating that angle.

For one line form the two-dimensional column $(I\cos\psi,I\sin\psi)$ from the plotted voltage in nV and phase. For a scan with $n$ columns subtract the mean and divide by $\sqrt n$. Write $p$ for the largest singular value of the resulting pump matrix, $d$ for the smaller singular value of the delay matrix. Both have units nV.

Assume the following observation law, with different constant backgrounds and real $2\times 2$ responses allowed in the two scans.

* The noiseless pump columns have form $o_P+B_P(\cos\phi_j,\sin\phi_j)^T$. Constant phase offsets, reflections and a fixed nonzero visibility are absorbed in $B_P$.
* The noiseless delay columns have form $o_D+B_D((M_j v)_z,(M_j v)_y)^T$ for a common $|v|\le1$, $M_j=M(t_j)$. The response includes the scale of the prepared signal. In particular a normalized coherent component can be used as $v$ with its amplitude in $B_D$. Require $\|B_D\|_{\rm op}\le\kappa\|B_P\|_{\rm op}$. This explicit gain assumption relates the two scans. It is not a consequence of unitality.
* Allow arbitrary additive deviations from the two models, with centred, sample-normalized operator norms at most $e_P,e_D$. These may include other cycles, amplitude variation, phase jitter and reading error. Each norm is the largest RMS fluctuation projected on a fixed unit direction after mean subtraction. No independence or Gaussian law is required.

**Theorem.** For any family of real contractions $M_j$ satisfying $(M_j)_{zz}\ge c>0$ at the sampled times, these assumptions imply

$$
d\le e_D+\sqrt{2}\,\kappa (p+e_P)\sqrt{1-c^2}. \tag{6}
$$

In particular if $e_P=e_D=e$ the data require
$e\ge\max(0,(d-Kp)/(1+K))$, $K=\sqrt{2}\kappa\sqrt{1-c^2}$. Conversely the lower bound on the worst opposite-hand probability, without assuming retention, is
$(1-\sqrt{1-\xi^2})/2$ with $\xi=(d-e_D)_+/[\sqrt2\kappa(p+e_P)]$ for a positive denominator and $\xi\le1$. If the bound is applied when some sampled $M_{zz}\le0$, that probability is already at least $1/2$. A ratio above one is incompatible even with the unconstrained contraction law, by the unit norm bound on both input quadratures.

**Proof.** The twelve equally spaced pump unit vectors have zero mean and second moment $I_2/2$. Hence $\|B_P\|_{\rm op}\le\sqrt2(p+e_P)$ by the triangle inequality. Write $q_j=M_j^T e_z$. Since $|q_j|\le1$ and $(q_j)_z\ge c$,

$$
|q_j-c e_z|^2\le1-c^2.
$$

Thus every signal $(M_j v)_z$ is within $\sqrt{1-c^2}$ of the **same** number $c v_z$. Its centred RMS is bounded by that radius. Choose a unit output direction perpendicular to the second column of $B_D$ (any direction if that column vanishes). Its projected RMS after centring is at most $\|B_D\|_{\rm op}\sqrt{1-c^2}+e_D$. The minimum over directions is $d$. This proves (6), including singular responses. Solving (6) for $c$ gives the probability bound by taking $c$ to be the minimum sampled $M_{zz}$ if positive.

**Sharpness for the contraction class.** For $c\ge1/\sqrt2$ take $B_P=I$, $B_D=\kappa I$, $v=e_y$, and four equally weighted maps. Rotate about $x$ by $\pm\arccos c$ and then independently choose whether to rotate about $z$ by $\pi$. All four maps have $M_{zz}=c$. The two signal coordinates take the four sign combinations $(\pm R_c,\pm c)$. Hence $d=\kappa R_c$, $p=1/\sqrt2$, attaining (6) without errors. These are even unitary Bloch rotations. The example concerns an arbitrary collection of maps, without requiring a common generator or the particular time grid of the experiment.

**Application.** We used $I$ as a voltage amplitude as labelled in Fig. 4. For centred complex values $w$, the two squared singular values are $(\overline{|w|^2}\pm|\overline{w^2}|)/2$, with bars denoting sample means. The following are conditional incompatibility thresholds. The last two columns assume $\kappa=1.10$.

| Line | $p$ (nV) | $d$ (nV) | minimum required $e$ from (6) for 99% retention (nV) | lower bound on $p_*$ for $e=0.75$ nV |
|---|---:|---:|---:|---:|
| G | 2.4275 | 1.9413 | 0.9085 | 0.0147 |
| V | 2.0661 | 1.4873 | 0.6473 | 0.0071 |

For example the G line excludes 99% storage through the scan under those budgets. V alone does not by this bound. This does **not** assert a measured noise ceiling. The gain assumption permits a ten percent increase, with any decrease. A sufficiently weakly calibrated pair of scans cannot exclude storage this way. With the four-pixel perturbation above, using $I<4$ nV, the complex displacement is at most $0.020+4(0.015)=0.080$ nV. Centring cannot increase normalized Frobenius norm. Even enlarging the 0.75 allowance to 0.84 for reading error still excludes 99% on G.

**Feasibility check.** To check that the illustrative error class is nonempty, use free evolution from $v=e_z$, with separate affine responses fitted by least squares on the cosine and sine of $\phi_j$ or $2\pi\nu t_j$, including intercepts. In G and V respectively the fitted gain ratios are 0.845 and 0.827. The pump residual operator norms are 0.435 and 0.343 nV, and the delay ones are 0.583 and 0.490 nV. Thus even 0.60 nV admits a free model on the digitized table. This feasibility calculation fits the delay data and does not calibrate the true errors. Without an external bound on errors and gain, (6) remains a tradeoff.

**Non-identification at this precision.** Refit the two responses by least squares with separate offsets for the alternatives suggested in the review. Start from $e_z$ and use microseconds. For $b=0$ and $w^2=\Omega^2-\gamma^2/4>0$, the delay regressors are $e^{-\gamma t/2}(\cos wt+(\gamma/2w)\sin wt,(\Omega/w)\sin wt)$. For $\gamma=0$, $w^2=\Omega^2+b^2$, they are $((b^2+\Omega^2\cos wt)/w^2,(\Omega/w)\sin wt)$. These follow by substitution in the two-state system. The pump regressors are unchanged. Below are the ratio of fitted operator gains and the directional delay residual in nV, i.e. the operator norm of the residual divided by $\sqrt{14}$.

| $(b,\gamma)$ | G ratio | G error | V ratio | V error |
|---|---:|---:|---:|---:|
| $(0,0)$ | 0.8452 | 0.5830 | 0.8272 | 0.4901 |
| $(0,0.5)$ | 1.0060 | 0.4947 | 1.0037 | 0.5040 |
| $(1,0)$ | 0.8640 | 0.5825 | 0.8608 | 0.4444 |

Both alternatives fit at about the same level or better. All six fits pass the same 1.10 gain cap and a 0.60 nV illustrative error budget. See [revision.py](revision.py) and [revision.txt](revision.txt) for the origin checks, gains, norm and ordinary RMS errors. The two alternatives illustrate ambiguity at this error level. The dephasing rate, the bias and the instrument uncertainty remain undetermined. A second calculation in [refit_cross.py](refit_cross.py) propagates (1) directly by a matrix series and fits both real outputs by QR factorization. It reproduces every table entry to the displayed precision using the same observations.

## 6. What is added

The splitting, the experiment, its observed oscillation, its fitted frequencies and its pump phase law belong to the cited experimental work. The two-state dynamics and collisional suppression are established physics. In particular [Bahrami and Shafiee, Eqs. (4)–(7)](https://arxiv.org/pdf/1110.3545#page=3) already treat a biased doublet with pure dephasing. In the same ordered well basis, drop the scalar Hamiltonian term and put $\omega_x=-\Omega/2$, $\omega_z=b/2$ and $\lambda=\gamma$. Then $-\lambda(\rho-Z\rho Z)/2$ damps the two transverse Bloch components at rate $\gamma$, giving exactly (1). Reversing the well order reverses the sign of the bias. We use this model as input. [Trost and Hornberger](https://arxiv.org/abs/0811.2140) study collisional stabilization, [Bahrami, Shafiee and Bassi](https://arxiv.org/abs/1202.0201) estimate scattering decoherence, and [Coles, Gheorghiu and Griffiths, Eq. (7)](https://arxiv.org/pdf/1205.6188#page=4) give the unbiased generator up to axes and a factor of two in the damping convention. [Darquié et al., abstract](https://doi.org/10.1002/chir.20911) and [Quack, Seyfang and Wichmann](https://pmc.ncbi.nlm.nih.gov/articles/PMC9491092/) discuss the separate spectroscopic challenge of parity violation. [Martínez-Gil, Bargueño and Miret-Artés](https://arxiv.org/abs/2504.03344) treat an interacting chiral environment with a different, nonlinear model.

The contributions proposed here are the uniform finite-horizon bounds including joint bias and dephasing, a sensitivity check of the plotted points, and the contraction inequality translating the two scans into a necessary readout budget for storage. Equations (1)–(3) specify or derive the model inputs to these contributions. Equation (6) needs neither a semigroup nor the exponential approximation. All claims of applicability concern the stated experiment, doublet assumptions and observation law. Identifying all microscopic environmental couplings or validating storage over 100 periods would require additional information.
