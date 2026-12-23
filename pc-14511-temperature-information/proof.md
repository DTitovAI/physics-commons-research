# A temperature observable in the summed LISA spectrum and when it disappears

[PC-14511](https://openrsi.foundation/openrsi-physics/commons/p/PC-014511/)

## 1. Answer and assumptions

A break measures a redshifted frequency, not generally a temperature. The two sound breaks alone measure a temperature-to-size ratio and a shell thickness. The acoustic area adds a strength-duration-size product. A turbulent break ratio can constrain a speed divided by a lifetime factor. There is an additional shape measurement in the logarithmic unequal-duration prescription of [Caprini et al., equations (2.15)–(2.17)](https://arxiv.org/abs/2403.03723). It can fix the temperature **without** fixing the turbulence efficiency or number of turnovers, even in the presence of overlapping acoustic and binary contributions. It is lost in a common broken-power-law approximation. We prove these statements, quantify how small a change of spectral shape can hide the effect, and give a criterion for any specified set of measured bins, calibrations and spectral uncertainties. No observed data, errors or uncertainty class are specified in the question, so a universal forecast in percent would be underdetermined.

Work in the radiation-dominated model of that paper with known redshift factors and energy degrees of freedom. Put
$$u=H_{*,0}\simeq16.5\,\mu{\rm Hz}\,(g_*/100)^{1/6}T_*/(100\,{\rm GeV}),\quad
r=H_*R_*,\quad X=u/r,\quad s=\epsilon K,\quad \Gamma=4/3.$$
Here $0<s\le K\le1$, $N>0$ is the effective duration in eddy times, and $\epsilon$ is the conversion convention of equation (2.13). Use positive finite parameters. The acoustic breaks and the stress break in common frequency units are
$$a=.2X,\quad c=.5X/\Delta,\quad b=2.2X.$$
Write $S$ for sound, $M$ for magnetohydrodynamic turbulence. Remove known overall redshift normalizations. Take
$$
S=C_s A\,\frac{P(f)}{\int_0^\infty P(f)\,d\log f},\quad
P(f)=\frac{f^3}{(1+(f/a)^2)(1+(f/c)^4)},\qquad
A=K^2 r\min(1,r\sqrt{\Gamma/K}).
$$
For the explicit wall model $\Delta=|v_w-c_s|/\max(v_w,c_s)>0$, retain each of $c_s(1-\Delta)$ and $c_s/(1-\Delta)$ satisfying the physical branch conditions, including the speed limit. This prescription concerns subsonic deflagrations and detonations. Other shell models need their own inverse image of $\Delta$. The sonic limit requires separate modeling if a break escapes the band.

Use the piecewise logarithmic duration model, treated exactly **within this approximation**:
$$
M=C_m s^2(f/X)^3 J(f)\log^2(1+\min(d,u/(2\pi f))),\qquad
J(f)=(1+(f/b)^\alpha)^{-11/(3\alpha)},
$$
$$d=Nr/(2\pi\sqrt{s/\Gamma}),\qquad t=u/(2\pi d)=X\sqrt{s/\Gamma}/N.$$
$t$ is the join of the two branches. It is distinct from the effective smoothed break $u/(2\pi\log(1+d))$ in (2.19). Use $2<\alpha<7/3$ including 2.15, and known positive $C_s,C_m$. These exponents and amplitude conversions are template assumptions. Allowing uncertain ones is addressed below. Common factors removed in the example leave $.11$ and $3(.085)$ respectively.

## 2. Separation from an unresolved sum in the ideal experiment

Consider exact data on an open frequency band after calibrated response reduction. The sum in energy units is
$$S+M+E f^{2/3}+G F(f),$$
where $F$ is a known nonzero real-analytic Galactic shape decaying faster than any power at infinity, for example the exponential and tanh cut-off shape in Section 3 of Caprini et al. Both binary amplitudes are unknown. The argument also tolerates an unknown member of such a fast-decaying analytic family for recovering the plasma part. Noise must first be independently calibrated or eliminated, for example by a known channel combination annihilating noise columns and retaining nonzero sky response. Section 4 treats joint fits.

**Theorem.** With both plasma components positive, any open subinterval on the high branch $f>t$ identifies $u,X,s,\alpha,\Delta,K$ in this model. It fixes $r$ and $\epsilon$. It need not identify $N$. On a low-only band one recovers $X,\alpha,\Delta,A$ and $s^2\log^2(1+d)$, subject also to the branch inequality. Observing the join fixes $t$, hence $N$ when $X,s$ are known. The claims describe equality of ideal spectra. They do not prescribe numerical continuation of noisy data.

**Proof.** On a subinterval away from any proposed join, extend each proposed analytic branch as a mathematical function on positive frequencies. Equality there implies equality of those extensions, so compare their large-frequency coefficients. First subtract the coefficient of $f^{2/3}$. The leading remaining exponents are $-8/3$ on the high branch and $-2/3$ for the extended plateau. They cannot match each other. Use a common subinterval whenever comparing proposed joins. A join inside the data is also visible as a nonzero derivative jump of $M$.

On the high branch put $Q(z)=\log(1+z)/z$. Then
$$M=M_0 f^{-8/3}Q(u/(2\pi f))^2(1+(b/f)^\alpha)^{-11/(3\alpha)},\quad
M_0=C_m s^2 X^{-3} b^{11/3}(u/(2\pi))^2.$$
The first three terms in the sum after foreground power removal are
$$M_0 f^{-8/3}+S_0 f^{-3}-M_0(u/(2\pi)) f^{-11/3},$$
because $Q(z)^2=1-z+O(z^2)$ and $S=S_0 f^{-3}(1-a^2/f^2+O(f^{-4}))$. Their coefficients give $M_0,S_0,u$. Subtract the entire $M_0 f^{-8/3} Q^2$ and $S_0 f^{-3}$. The first residual term is
$$-M_0(11/(3\alpha))b^\alpha f^{-8/3-\alpha}.$$
It precedes the acoustic exponent $-5$ because $\alpha<7/3$. Its exponent and coefficient recover $\alpha,b$, thus $X$, then $s$ from $M_0$ and $r$ from $u/X$. This subtraction removes the second logarithmic correction as well, which could otherwise mask the stress correction.

On the low branch the extended turbulent term is
$$L_0 f^{-2/3}(1+(b/f)^\alpha)^{-11/(3\alpha)},\qquad
L_0=C_m s^2 X^{-3}b^{11/3}\log^2(1+d).$$
The first two exponents $-2/3$ and $-2/3-\alpha$ precede sound. They recover $L_0,\alpha,b$ by the same coefficient argument.

In either case subtract the recovered turbulent function on the relevant branch. The sound expansion after division by $S_0 f^{-3}$ starts
$$1-a^2/f^2+(a^4-c^4)/f^4+O(f^{-6}).$$
The fast foreground contributes no power coefficients. Thus the sound breaks and normalization are determined, giving $\Delta,A$ and checking the shared $X$. For a known $r$, the inverse is unique:
$$K=\begin{cases}
(A/r)^{1/2}& A\le\Gamma^2r^5,\\
(A/(\sqrt\Gamma\,r^2))^{2/3}& A\ge\Gamma^2r^5 .
\end{cases}$$
The branches agree at $K=\Gamma r^2$. Reject nonphysical values. This completes the extraction.

Conversely the listed combinations and band inequalities suffice to reconstruct the same plasma spectrum. For low-only data choose admissible $r,d$, set $u=Xr$, recover $K$ as above, take $s$ from the plateau product, $\epsilon=s/K$, and $N=2\pi d\sqrt{s/\Gamma}/r$. Require $t\ge f_{\max}$. For high-only data varying $N$ with $t\le f_{\min}$ is undetectable. For two separated observed bands on opposite branches the two normalizations give $d$ even if the join lies in the gap. If sound is absent, a high turbulent band can still yield $u,X,s,\alpha$ but cannot split $K,\epsilon$ or supply $v_w$. If turbulence is absent, sound supplies only $X,\Delta,A$. Vanishing components do not supply break locations.

## 3. Which combinations survive partial feature resolution?

Use a feature only when it can be fitted jointly. The following table gives constraints for any subset. Multiplicative constants in the definitions above are understood. A non-detection gives inequalities when a limit is available.

| Resolved measurement | Combination after known factors |
|---|---|
| First acoustic break or stress break | $X=u/r$ |
| Second sound break alone | $X/\Delta$ |
| Ratio of sound breaks | $1/\Delta$ |
| Integrated acoustic amplitude | $K^2r$ on the long branch, $\sqrt\Gamma K^{3/2}r^2$ on the short |
| Duration join alone | $X\sqrt{s}/N$ |
| Join divided by stress break | $\sqrt{s}/N$ |
| High turbulent tail coefficient | $s^2 u^2 X^{2/3}$ |
| Plateau-branch coefficient in Section 2 | $s^2 X^{2/3}\log^2(1+d)$ |
| First logarithmic correction divided by leading turbulent coefficient | $-u/(2\pi)$ |

For a direct measured height use $S(f)$ or $M(f)$, keeping all unresolved breaks in its shape. In particular, the high coefficient becomes proportional to $s^2r^2$ only **after** division by $X^{8/3}$. For monomials take rows of powers in $\log(u,r,K,\Delta,s,N)$ and keep only available rows. Intersect the affine equations with the branch inequalities and physical ranges. An exponent vector gives a fixed product iff it is orthogonal to the span of all feasible log differences (row span when inequalities allow relative interior in the equality plane). Check consistency between branches and across any common nuisance parameters. For the plateau product scan $d>0$, adding its defining log row and factoring out its logarithm at each value. This procedure describes the full inverse set, including disconnected wall branches. If $N$ is known, $t/X$ fixes $s$, and the high coefficient with known $X$ supplies $u$ without the logarithmic correction. If $g_*$ or the expansion history are uncertain, constrain the redshifted scale and amplitude conversion jointly with those quantities. An unknown shell conversion leaves a thickness constraint in place of a unique wall speed.

**What the short-duration approximation loses.** Replacing the squared logarithm by
$$(u/(2\pi t))^2(1+(f/t)^4)^{-1/2}$$
corresponds to the smoothed approximation with the short-duration break of (2.18)–(2.20). In it the transformation
$$u'=u/\lambda^2,\quad r'=r/\lambda^2,\quad s'=\lambda^2s,\quad
N'=\lambda N,\quad \Delta'=\Delta$$
fixes $X,t,s^2r^2$. Keep $A$ fixed by taking $K'=\lambda K$ on the long branch or $\lambda^{8/3}K$ on the short, within the same branch, and use the Section 2 inverse across joins. Set $\epsilon'=s'/K'$ and check all physical ranges. This is the degeneracy of [submission 3932](https://github.com/OpenRSI-Foundation/physics-commons/issues/3932). If one uses the more accurate smoothed frequency $t_{\rm eff}=u/(2\pi\log(1+d))$ instead, a free duration can be retuned to keep this frequency fixed by choosing $d'=\exp(u'/(2\pi t_{\rm eff}))-1$ and the corresponding $N'$, provided the smoothing exponent stays fixed. The **frequency-dependent** logarithmic curvature is crucial.

## 4. Finite measurements, uncertain shapes and calibration

There is a two-frequency version of the high-branch shape test. For $f_1<f_2$ above the join with stress shape known and $M$ isolated, the ratio of $M/(fJ)$ equals $[Q(z_1)/Q(z_2)]^2$, $z_i=u/(2\pi f_i)$. Its derivative in log ratio per log $u$ is
$$-2[\delta(z_1)-\delta(z_2)]<0,\qquad
\delta(z)=1-\frac z{(1+z)\log(1+z)}.$$
Indeed the derivative of $z/((1+z)\log(1+z))$ has sign $\log(1+z)-z$. Thus bisection gives a unique compatible scale for error-free inputs. A log-ratio interval maps directly to an interval of scales, potentially very wide. The derivative tends to zero with $u/f_1$. Two arbitrary bins in the **sum** cannot be used this way without separation.

For the compensated family above the exact log ratio in turbulence is
$$R(f)=2\log\frac{Q(u'/(2\pi\max(f,t)))}{Q(u/(2\pi\max(f,t)))}.$$
It is constant below the join and monotone above by the same derivative argument. For each candidate allow an independent multiplicative shape error with log magnitude at most $e$ at each measured frequency. The two sets of turbulent curves intersect iff $2e\ge\sup|R|$, by taking the midpoint in log space. If their relative normalization can additionally float without bounds, the exact criterion is $4e\ge\sup R-\inf R$ by centering the range. Use extrema on the measured set. A smoothness prior, shared calibration or amplitude bounds may disallow this construction. In the fixed-normalization case the same sound term and the same foregrounds can be added to the matched curves. Identical curves also stay identical under bin integration and instrument response.

**General data-space rule.** Stack measured channel spectra, frequency bins and, if useful, time segments. Fix a physical point and any nonlinear nuisance parameters, including plasma shape, foreground shape and multiplicative calibration when required. Form the predicted vector $m$ by applying the calibrated response and bin integrals to the sum. After subtracting known centers let $C$ be the compact convex set of additive shifts. Examples are the image of a bounded set of binary amplitudes through foreground columns, transfer columns for acceleration and optical noise *powers*, and integrated template error envelopes. Enforce correlations across bins with common coefficients. Let the observational error lie in $\|\Sigma^{-1/2}e\|_2\le \eta$ with $\Sigma$ positive definite. The point fits $y$ iff for every real vector $w$,
$$w^\top(y-m)\le h_C(w)+\eta\sqrt{w^\top\Sigma w},\qquad
h_C(w)=\max_{v\in C}w^\top v.$$
This follows from separation of a closed convex sum. For a centered calibration ellipsoid $v=Bz,\|z\|_2\le1$, its support is $\|B^\top w\|_2$; independent symmetric box coefficients of radii $b_i$ give $\sum_i b_i|(B^\top w)_i|$. For nonlinear shape ranges or a nonconvex set take a **union** of such tests, using one common choice for all bins. Project the compatible set onto any requested combination. Coverage follows from the adopted error region and admissibility of the true nuisance parameters. It requires a justified experimental error model.

Equivalently two points can give indistinguishable data in this bounded-error experiment exactly when
$$\min_{v_i\in C_i}\|\Sigma^{-1/2}(m_1-m_2+v_1-v_2)\|_2\le2\eta$$
for some permitted nonlinear choices, by the midpoint construction. For unconstrained common column space, project the whitened difference off the whitened columns. If calibration is fixed globally across alternatives, restrict the admissible pairs accordingly. For independent bin-wise freedom able to span the entire difference, there is no residual information about that direction. For small perturbations one can similarly project the signal Jacobian to diagnose local conditioning, but finite differences between actual models are the global test. This specifies what survives foregrounds and calibrated noise without assuming that the peaks have already been assigned to components.

## 5. Controlled falsification test and scope

Use $g_*=100$, $u=.0165$ mHz, $r=.01$, $K=.1$, $s=.02$, $N=2$, $v_w=.8$, $c_s=1/\sqrt3$, $\alpha=2.15$. Take 160 logarithmically spaced frequencies from .04 to 30 mHz and $\lambda=1.2$. The illustrative temperatures are 100 and 69.44 GeV. The smoothed short-duration spectra agree. With logarithmic duration, the largest relative difference of the **summed plasma signals** on this grid is about $9.62\times10^{-5}$. A per-model log radius of about .00390 in the turbulent shape permits exact overlap at fixed normalization, about .00194 with free relative normalization. These are requirements for this pair of alternatives and the specified error convention, not estimates of LISA uncertainty.

The script also inverts a noiseless isolated ratio, checks a distinct low-only alternative, and fits four illustrative free columns $f^{2/3}$, a Galactic cutoff, $f^{-1}$ and $f^3$ with frequencies in mHz. The latter two are simple smooth nuisance directions for a stress test. A mission fit needs the actual response and noise covariance. Here the norm of the summed difference divided by the reference peak falls from about $4.43\times10^{-6}$ to $1.45\times10^{-6}$. The joint Jacobian with unit-norm columns has full local rank 11 yet smallest singular value about $1.65\times10^{-7}$. This explains why algebraic uniqueness is insufficient for a stable temperature determination. The acoustic area used in the script follows by partial fractions in $f^2$.

### Relation to previous work

The physical templates, estimates of the break constants and binary foreground models are from [Caprini et al.](https://arxiv.org/abs/2403.03723). See also the [2026 review](https://arxiv.org/abs/2602.02861) and the simulation-based analysis of [Biekötter, Dashko and Radchenko](https://arxiv.org/abs/2611.25036), which adopts a fixed turbulent fraction. [3932](https://github.com/OpenRSI-Foundation/physics-commons/issues/3932) already gives the simplified feature symmetry and row deletion. The additional results here are the global extraction from the **sum** with the piecewise logarithm, its different low-branch inverse, the finite-frequency curvature test and exact ambiguity thresholds. These do not validate a plasma simulation at the accuracy required to resolve the curvature. Changing the source law can remove it entirely.

## 6. Even a noiseless four-year Gaussian spectrum can fail: a certified two-point bound

For the specific pair in Section 5 consider an optimistic stochastic experiment. For each positive Fourier frequency $f_j=j/\mathcal T$ through 500 mHz take three independent zero-mean circular complex Gaussians with variance $S(f_j)+M(f_j)$ and independence between bins. Frequencies are in mHz, so four Julian years give $\mathcal T=126230.4$ in inverse mHz and 63115200 positive bins. The lower-temperature model has the larger turbulent power. **For equal prior probabilities even the optimal test errs with probability greater than 49.38 percent** in this experiment. Any parameter-independent response, bin averaging and addition of common independent foregrounds or detector noise preserve the lower bound on error. Indeed the test could be simulated from the ideal experiment, including a linear response producing any shared channel covariance factor multiplying the spectrum. This does not describe extra information outside that experiment, such as a different spectral law, non-Gaussian statistics, independent source information or constraints tying the other parameters to the temperature.

Here is a rational certificate. Let $e(f)$ denote the increase in summed power divided by its original value. For a variance change by a factor $1+e$, the relative entropy of one complex observation under the larger variance against the smaller is $e-\log(1+e)\le e^2/2$, by direct Gaussian integration. Exposures and powers in this section use the stated template constants exactly. For the ideal data, relative entropies add.

Since $\log(1+z)\le z(2+z)/(2(1+z))$ by integrating the convex function $1/(1+z)$ with its chord, $0\le\delta(z)\le z/2$. Hence $0\le R(f)\le (u-u')/(2\pi\max(f,t))$. On a panel $[x,y]$ write $m=\max(x,.101)$. The ratio $M/S$ at the higher temperature is bounded above by
$$H=18(1+(y/.33)^2)(1+(y/2.96)^4)\min(1,(3.63/x)^{11/3})(.00263/m)^2,$$
taking the minimum as one at zero. Indeed $2.96<c<2.97$, $t>.101$, $u/(2\pi)<.00263$, and $C_m s^2\int P\,d\log f/(C_s A X^3)<18$. For the last bound use
$$\int P\,d\log f=\frac{\pi a^2 c^4}{2(a^4+c^4)}\left(\frac{a^2+c^2}{\sqrt2 c}-a\right)$$
and $3.14<\pi<22/7$, $\sqrt2>1.41$, $\sqrt{\Gamma/K}>3.65$. Since $(u-u')/(2\pi)<.000804$, the inequality $\exp(w)\le1/(1-w)$ for $0\le w<1$ gives
$$e(f)=\frac{M}{S+M}(\exp R-1)\le\frac H{1+H}\frac{.000804}{m-.000804}.$$
Take the first panel $[0,.101]$, multiply right endpoints by $1.1$ and clip the last at 500. Each panel has at most $1+\mathcal T(y-x)$ bins. Summing the squared bounds times $3(1+\mathcal T(y-x))/2$ over all 91 panels gives relative entropy below $.0003$. The script rounds the cube root upward on a grid of step $10^{-12}$ and each panel upper bound upward to units of $10^{-15}$ using integer comparisons. It obtains $281935751389/10^{15}$. Pinsker's inequality now gives equal-prior error at least $(1-\sqrt{.0003/2})/2>.4938$. The nuisance settings differ between the two source models, so this also lower-bounds worst-case testing error if both are allowed. It is a counterexample to guaranteed discrimination from this kind of detection, not a universal limit at every signal strength and shape.
