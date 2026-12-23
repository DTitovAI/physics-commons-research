# Can spectral curvature detect a finite binary population in one pulsar timing array?

## Answer for a specified prospective experiment

For [PC-8644](https://openrsi.foundation/openrsi-physics/commons/p/PC-008644/) the answer in the model below is **yes for a sensitive array and a sufficiently large discrete component**. With 100 pulsars over 30 years, a nominal 100 ns white timing error and our central count model, a joint test detects an entirely binary background on 3,139 of 4,096 simulated skies. A prechosen single-bin test detects it on 530. The joint rate drops to 2,147 if half the ensemble power is smooth. At 1,000 ns the joint test has little useful discrimination in this model. Each test uses one observed array. Replicate skies estimate the operating characteristics.

When the true smooth strain amplitude is 1.2 times the assumed value, the nominal rule reports 1,334 false positives in 4,096 trials. We therefore give a second calibration valid over a continuous rectangle of amplitude and red-noise uncertainties. Under that rule the joint detection counts for the all-binary and half-binary skies are 2,486 and 1,250 on a fresh sample.

The **exact** dependence for the excess expected quadratic statistic is a square law in the binary mean-power fraction, with population shape fixed. Test power itself need not obey this law. A power fraction without a population and observation model does not specify performance.

## 1. Question and comparisons

[Ellis et al., §II.C, (5)–(8)](https://arxiv.org/abs/2308.08546) propose a second-difference excursion diagnostic. Here the sign is positive for an upward fluctuation. The [NG15 discreteness study](https://arxiv.org/abs/2404.07020) and the [customized noise study, §V](https://arxiv.org/abs/2606.28554) motivate measuring false-alarm risk. We make no assertion that an observed 16 nHz feature is astrophysical. [Moreschi et al., Table 1 and (7)–(10)](https://arxiv.org/abs/2610.08906) use a synthetic future array and compare spectral models. [Bi, Wu and Huang](https://arxiv.org/abs/2610.32809) distinguish power fluctuations from interference in angular spectra. [Xiao Huang, #3934](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934) gives a characteristic-function method for independent replicate spectra with additive Gaussian errors on powers. Our errors enter the timing amplitudes, power recovery is quadratic, the bins are coupled and the calibration includes single-sky wave fluctuations even for a perfectly smooth *ensemble* spectrum.

This is a reproducible planned-design calculation. The observation plan below is ours. It borrows the scale of the array, cadence and band from Moreschi et al. and does not reproduce their injection pipeline. All draws, fitted responses, thresholds and raw counts are specified by [check.py](check.py) and [checks.txt](checks.txt). No timing data are fitted.

## 2. Experiment and units

Fix 100 independent isotropic pulsar directions once, shared by all realizations. Take 780 potential observations in 30 Julian years at fractions $(i+1/2+U_i)/780$, with independent $U_i$ uniform on $[-0.14,0.14]$, dropping epochs independently with probability 0.10. The common schedule retains 713 epochs. Time is now in units of the baseline and residuals in ns. Fit a constant, a linear and a quadratic trend jointly with 30 cosine and sine pairs at harmonics $j=1,\ldots,30$. Let $R$ be the 60 harmonic rows of the ordinary least-squares inverse. The check verifies the response to all 63 columns. Any quadratic spin drift is removed exactly.

For $y=365.25(86400)$ seconds and $A=2.4\,10^{-15}$ define the one-quadrature variance template
$$
 b(k;A,\gamma)=\frac{(10^9 y A)^2}{12\pi^2\,30}(k/30)^{-\gamma},
 \qquad b_j=b(j;A,13/3).
$$
This is the circular GW-driven timing PSD multiplied by the fundamental frequency spacing. Inject two interior frequencies per bin $k=j\pm1/4$, each with variance $q_k=b(k;A,13/3)/2$ per quadrature. The use of two nodes is a finite quadrature model of off-grid leakage. Form $U$ by applying $R$ to the actual cosine and sine columns at these nodes, multiplying each column by $\sqrt{q_k}$. Put $S=UU^t$.

Write $H_{aa}=1$ and $H_{ab}=1/2+(3/2)x\log x-x/4$ for $a\ne b$, where $x=(1-p_a\cdot p_b)/2$. For a smooth Gaussian sky the 60 by 100 recovered amplitudes have covariance $S\otimes H$ in row order. Each pulsar has independent Gaussian timing noise with recovered covariance
$$
 N=\sigma^2 RR^t+r^2\operatorname{diag}_{j,\mathrm{quadrature}} b(j;10^{-15},4).
$$
We use $\sigma=100,300,1000$ ns and nominal $r=1$. The second term describes independent on-grid red coefficients before the fit, using the exact harmonic response of $R$. The Gaussian calculation acts on the sufficient linear combinations for this estimator and is exactly equivalent to projecting the specified noise in the time domain.

## 3. Binary skies with the same covariance

For each node take an independent Poisson number of sources with mean
$$
 \lambda_k=\tfrac12\min(40,\lambda_{10}(10/j)^{11/3}),
 \qquad \lambda_{10}\in\{0.3,1,3\}.
$$
These are effective bright populations. The exponent follows the circular residence-time scaling. The cap, amplitudes and distance cutoff specify a forecast family, not a fitted merger population. Each binary is monochromatic over the experiment. Use a uniform direction $n$, a real transverse orthonormal pair $l,m$ and the pulsar responses
$$
 F^+_a+iF^\times_a=\frac{(p_a\cdot l+i p_a\cdot m)^2}{2(1+n\cdot p_a)} .
$$
Rotate the two real components by a common uniform angle to give $F'_a,G'_a$. With independent uniform inclination cosine $c\in[-1,1]$, phase $\varphi$ and pulsar phases $\alpha_a$ uniform on the circle, and independent distance $d$ with density proportional to $d^2$ on $[0.2,1]$, take the complex mark
$$
 z_a=\sqrt{15/2}\frac{d^{-1}}{\sqrt{\mathbb E d^{-2}}}
 e^{i\varphi}(1-e^{i\alpha_a})
 \left[\tfrac12(1+c^2)F'_a+i cG'_a\right].
$$
Independent pulsar phases are a random-phase approximation. Compare [Bi et al., (25)–(29)](https://arxiv.org/abs/2610.32809). We use both quadratures, the real and imaginary parts. Inclination and polarization averaging multiply the antenna dot product by $2/5$. The Earth phase gives a further factor $1/2$ per real quadrature and zero mixed covariance after the inclination average. The antenna average is [Allen, (2.2)–(2.4) and Appendix D](https://arxiv.org/abs/2205.05637), with coincident value $1/3$. Thus the prefactor gives $3/2$ times Allen's curve, with a further doubling only on the diagonal from the pulsar term. Each quadrature has mean zero and covariance $H$. The mixed quadrature covariance is zero.

Sum the marks within a node and divide by $\sqrt{\lambda_k}$. Apply $U$ to the resulting 120 rows to obtain $B$. This sums waves before squaring. A purely smooth draw $G$ is Gaussian with precisely the same covariance. Generate the fitted data as
$$
 Y=a(\sqrt f\,G+\sqrt{1-f}\,B)+\mathcal N,
$$
using independent components. Here $a$ is a strain amplitude multiplier, nominally one, and $f$ is the **smooth fraction of ensemble power** at every node. The signal covariance is independent of $f$. A realized fraction can differ. Smoothing is done by reducing source amplitudes at fixed rate. Reducing counts instead changes the law.

## 4. Recovery and two tests

Choose a fixed real symmetric spatial matrix $W$ with zero diagonal and $\operatorname{tr}(WH)=1$. Specifically set $K=(H+0.25I)^{-1}$, $J=KHK$, solve $(K\circ K)d=\operatorname{diag}(J)$ with entrywise product, and normalize $J-K\operatorname{diag}(d)K$ to unit response. This is the projected inverse-covariance weight at the reference noise level. The system is nonsingular by positive definiteness. The cross terms retain information since $H$ has nonzero off-diagonals.

For fitted bin $i$ average $Y_\alpha W Y_\alpha^t$ over its two rows to get $p_i$. Independent noise has zero mean contribution. If the two node variances in bin $j$ are both multiplied by $v_j$ then $\mathbb E(p_i/b_i)=\sum_j L_{ij} v_j$, where
$$
 L_{ij}=(2 b_i)^{-1}\sum_{\alpha\in i,\ \beta\in j} U_{\alpha\beta}^2 .
$$
Here $\beta$ spans four input columns. The relative response has condition number 1.4091. Define the recovered center powers up to a common energy unit by
$$
 \widehat\Omega=\operatorname{diag}(j^{2/3})L^{-1}\operatorname{diag}(1/b_j)p .
$$
The exponent follows from $\Omega\propto f_{\rm GW}^2 h_c^2$. We recover center amplitudes of the two-node template, allowing signed estimates. Let $D$ form $2\widehat\Omega_i-\widehat\Omega_{i-1}-\widehat\Omega_{i+1}$ at centers 5 through 24. Write $Cp=D\widehat\Omega$ and $m=D(j^{2/3})$. These are genuine second differences, with nominal smooth curvature subtracted in the tests.

Under the nominal smooth null the covariance between *row* powers at $\alpha,\beta$ equals
$$
 2\left[S_{\alpha\beta}^2\operatorname{tr}(WHWH)
 +2S_{\alpha\beta}N_{\alpha\beta}\operatorname{tr}(WHW)
 +N_{\alpha\beta}^2\operatorname{tr}(W^2)\right].
$$
This follows by the two cross pairings in the real Gaussian fourth moment. Average both indices over quadratures to obtain $V=\operatorname{Cov}(p)$ and put $\Sigma=CVC^t$. The joint statistic is $Q=\|\Sigma^{-1/2}(Cp-m)\|^2$. The separate one-sided statistic is the centered contrast at bin 15 (about 15.84 nHz) divided by its null standard deviation. We do not take the better of the two after seeing an observation. The main rule uses $Q$.

## 5. Exact dilution of the excess mean

At nominal amplitudes write the whitened centered contrasts as $Y^t A_iY-d_i$ using the vectorized data and symmetric matrices. Let $X_k$ be the fitted vector from one mark at node $k$, including $1/\sqrt{\lambda_k}$ and the columns of $U$, and write $q(X)_i=X^t A_iX$. Then
$$
 \mathbb E_f Q=20+(1-f)^2\sum_k\lambda_k\,\mathbb E\|q(X_k)\|^2 .       \tag{1}
$$
Indeed the Gaussian pairings are unchanged because the covariance is fixed. The remaining fourth cumulant is additive over independent nodes. For a Poisson sum its log characteristic function is $\lambda_k(\mathbb E e^{it^t X_k}-1)$, so the fourth cumulant is the intensity times the raw fourth mark moment. Scaling a wave by $\sqrt{1-f}$ scales that cumulant by $(1-f)^2$. The distance cutoff supplies finite moments. This also proves a positive semidefinite excess-covariance formula by replacing the squared norm with $q q^t$. At fixed template the term for each node scales as $1/\lambda_k$. If counts are instead thinned by $1-f$ at fixed individual amplitudes and the same missing mean power is replaced by Gaussian waves, the excess scales as $1-f$. No identity for a rejection probability follows from (1). In particular rare, very loud marks can dominate a mean.

## 6. Finite-sample calibration, including a continuous nuisance range

For each nominal rule take the 7,600th smallest statistic among 7,999 independent null skies and reject strictly above it. Exchangeability with one fresh null bounds the unconditional rejection probability by $400/8000=0.05$. There is no chi-squared approximation. The guarantee averages over calibration randomness. We also report independent null validation.

For the 100 ns joint rule consider the rectangle $0.8\le a\le1.2,\ 1\le r\le2$. Keep the same nominal score. For one null draw use the same underlying Gaussian signal, white and red arrays at every corner, scaling their amplitudes as specified. Denote the four arrays by $Y_i$. Every array in the rectangle is a convex combination $\sum_i t_iY_i$ of these four. Define $B(X,Y)$ as the whitened vector of contrasts with $p$ replaced by its symmetric bilinear polarization and the same constant $m$ subtracted before whitening. Then
$$
 Q\big(\sum_i t_iY_i\big)^{1/2}
 =\left\|\sum_{i,j}t_i t_j B(Y_i,Y_j)\right\|
 \le \max_{i\le j}\|B(Y_i,Y_j)\| .
$$
This uses ten pairs, including the diagonal, and $\sum t_i t_j=1$. Calibrate the **squared bound** by the same order statistic on 7,999 fresh draws. The observed statistic is just $Q$. Coupling a new null draw to its bound and applying the rank argument gives size at most 5% at every point of the rectangle. The threshold can be conservative. In particular it controls the specified uncertainty without estimating either nuisance from the observed sky.

## 7. Forecast and limitations

All entries below are percentages of 4,096 new simulated skies per setting. Columns are smooth *power* fractions. For the first five rows use $\lambda_{10}=1$ and nominal amplitudes. Within a comparison the simulations share component draws across fractions to reduce noise. For the conservative calibration and validation the seeds are separate from the initial forecast. No sky in validation is used to set its threshold.

| Rule and white error | 0 | 0.25 | 0.50 | 0.75 | 0.90 | 1 (null) |
|---|---:|---:|---:|---:|---:|---:|
| Joint 100 ns | 76.6 | 67.0 | 52.4 | 29.1 | 10.4 | 4.7 |
| Bin 15 only, 100 ns | 12.9 | 11.6 | 10.2 | 8.0 | 6.4 | 5.7 |
| Joint 300 ns | 29.2 | 20.8 | 13.0 | 7.2 | 5.0 | 4.9 |
| Joint 1000 ns | 5.1 | 5.1 | 4.8 | 4.8 | 4.8 | 4.9 |
| Conservative 100 ns | 60.7 | 48.2 | 30.5 | 10.4 | 2.1 | 0.0 |
| Conservative, $a=1.2,r=2$ | 80.0 | 70.7 | 56.0 | 30.8 | 12.6 | 4.9 |
| Conservative, $a=0.8,r=1$ | 37.6 | 25.3 | 12.8 | 4.3 | 0.5 | 0.0 |

A zero in the last column means no rejections in that run. The conditional false-positive rate is unknown. The threshold for 100 ns rises from 32.8741 to 57.4912. Holding the nominal threshold fixed and doubling just the red amplitude gives 582 false positives out of 4,096. Changing only the smooth strain scale to 1.2 gives 1,334. The robust run at the high corner gives 199. Thus specifying timing and spectral uncertainties matters even with a cross-only statistic.

Conditional on each calibrated threshold, validation counts in any one cell are binomial. A distribution-free simultaneous 95% bound for all 42 displayed proportions is $\sqrt{\log(84/0.05)/(2\cdot4096)}<0.031$ absolute by Hoeffding and a union bound, before rounding. This bound covers simulation error for those thresholds, not uncertainty about population modeling, the realized array, or threshold recalibration. For a single cell the Monte Carlo standard error is at most $1/(2\sqrt{4096})=0.0078125$. The nominal rank bound is marginal over calibration and observation. A held-out fraction can exceed it.

At 100 ns, for $\lambda_{10}=0.3,1,3$, the joint nominal rejection counts at $f=0$ are 2,855, 3,139 and 3,045. At $f=0.5$ they are 2,093, 2,147 and 1,684. In contrast, the respective sample means of $Q$ at $f=0$ are about 1,295, 319 and 121. Fewer sources can give a very large quadratic mean without maximizing detection probability. Even at the central count, half binary power leaves roughly a quarter of the excess mean and considerably more than a quarter of the detection probability.

The calculation fixes the spectral slope, band, angular law and relative within-bin shape. It omits chirps, eccentricity, a fitted galaxy population, signals outside the band, detailed binary pulsar timing parameters, annual astrometric fits, chromatic noise and clock errors. The two nodes per bin should not be interpreted as an exact continuous frequency integral. The 100 ns case is an optimistic design. These results neither identify the actual origin of an observed spectrum nor exclude alternative spiky or non-Gaussian cosmological models. A real search would require survey-specific end-to-end recalibration. The planned-array result is a conditional forecast and a non-identifiability warning about dilution by itself.
