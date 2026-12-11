# A two-basis Schmidt-number witness using independent local Weyl randomization

**Denis Titov, Independent researcher.** Theoretical partial answer to [PC-5644](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5644).

## Observable and assumptions

On each of two \(d\)-level systems use the computational basis and its discrete Fourier basis, with the complex-conjugate target bases on Bob. All labels are in \(\mathbb Z_d\). Let \(S\) be the sum of the two probabilities that the corrected labels agree. A state has Schmidt number at most \(k\) if it is a mixture of pure states of Schmidt rank at most \(k\).

At each receiver, immediately before its measurement, apply a trusted random unitary, uniformly among the \(d^2\) Weyls \(X^aZ^b\). Take \(X|j\rangle=|j+1\rangle\), \(Z|j\rangle=e^{2\pi i j/d}|j\rangle\) and Fourier vectors \(|f_j\rangle=d^{-1/2}\sum_r e^{2\pi i jr/d}|r\rangle\). Use the computational or Fourier target as selected for that trial. Undo the known shift of the ideal label in the recorded outcome. Bob can equivalently use the conjugate of the Weyl defined by his two random indices. Draw the seeds independently on the two arms and independently of the source. Each local device is a fixed \(d\)-outcome POVM for each basis and is independent of the secret seed; the state is the same ensemble for both settings. Probabilities refer to the full normalized outcome distribution. These trusted random unitaries and classical relabeling are an additional physical control assumption.

**Theorem.** For any such fixed local POVMs, all inputs of Schmidt number at most \(k\) satisfy \(S\le1+k/d\). The bound is sharp as a maximum over all detectors within any set of upper calibration-error caps, including zero. With maximally entangled input \(\Phi_d\), local caps \(\epsilon_{A,s},\epsilon_{B,s}\) on the mean basis-state infidelity give the sharp worst-case score in \(d\ge3\),
\[
 \inf S(\Phi_d)=\sum_{s=Z,F}(1-\epsilon_{A,s})(1-\epsilon_{B,s}),\qquad 0\le\epsilon_{i,s}\le1 .
\]
Thus if this number exceeds \(1+k/d\), the idealized probabilities certify at least \(k+1\) entangled dimensions even with the least favourable fixed POVMs. Small calibrated errors can also be inverted on the entire outcome-difference distribution with an explicit stability constant.

## 1. What the randomization does to a general measurement

Suppress the arm and setting indices and write \(P_j\) for the target projectors and \(E_j\) for the actual effects. In the chosen basis the Weyls act by all cyclic shifts and all character phases independently, up to an irrelevant scalar phase and known signs. For output \(j\) after correction, dephasing kills every off-diagonal matrix entry of the averaged effect. If \(u\) is the applied label shift, an input basis vector with label \(l\) gives the raw output \(j+u\) on the shifted input \(l+u\). Averaging \(u\) shows
\[
 E^{\rm eff}_j=\sum_l h(j-l)P_l,\qquad
 h(t)=\frac1d\sum_l\langle l|E_{l+t}|l\rangle .
\]
The kets in this formula refer to the chosen target basis. \(h\) is a probability law, and \(h(0)\) is exactly the original mean calibration overlap. This holds for arbitrary effects and every \(d\), including composite \(d\).

On one arm, the effective POVMs in **both settings simultaneously** are realized by ideal measurements after a single local random-unitary channel. Choose the shift index with law \(h_Z\) and the Fourier-shift index independently with law \(h_F\). Their corresponding Weyl shifts the computational and Fourier labels as prescribed, with a sign change of the phase exponent for the conjugate basis. The effective conditional probabilities on each ideal label then have the preceding form. Because the two receivers draw independently, their joint averaged effects factor. The complete statistics on \(\rho\) in both measured settings equal the ideal two-setting statistics on \((\mathcal N_A\otimes\mathcal N_B)(\rho)\). This tensor product of local random unitaries preserves the set of Schmidt-number-at-most-\(k\) states.

The reduction of a single randomized measurement to classical confusion is an established randomized-compiling technique. The step used here is that the two circulant confusion laws, one per conjugate basis, have a common local Weyl-channel realization, which gives a dimensionality witness with a sharp calibrated performance guarantee. [Beale and Wallman](https://arxiv.org/abs/2304.06599)

## 2. Dimension bound, equality, and power

Let \(M_Z,M_F\) project onto the spans of \(|jj\rangle\) and \(|f_j\bar f_j\rangle\), respectively. The inner product between any vector in the first displayed basis and any vector in the second is \(1/d\). Hence \(M_ZM_F=M_FM_Z=\Phi_d\), the projector onto \(|\Phi_d\rangle=d^{-1/2}\sum_j|jj\rangle\). Positivity of \((I-M_Z)(I-M_F)\) gives \(M_Z+M_F\le I+\Phi_d\). On a normalized pure state with coefficient matrix \(D\) of rank at most \(k\), its Bell overlap is \(|\operatorname{Tr}D|^2/d\le k\|D\|_{\rm HS}^2/d=k/d\). Convexity extends this to mixed states. Applying the result after the effective channels gives the bound. Ideal detectors and the rank-\(k\) state \(k^{-1/2}\sum_{j<k}|jj\rangle\) attain \(1+k/d\). This sharpness is over an allowed calibration class; a particular detector may give a strictly smaller maximum. [Prior work on two-basis dimensionality bounds](https://www.nature.com/articles/s41534-025-00990-6)

On \(\Phi_d\), ideal labels always match in either basis and are uniform. Independent local shifts preserve the match with probability \(\sum_t h_{A,s}(t)h_{B,s}(t)\). Its zero-shift term is at least \((1-\epsilon_{A,s})(1-\epsilon_{B,s})\). For attainability take \(h_{A,s}=(1-\epsilon_{A,s})\delta_0+\epsilon_{A,s}\delta_1\) and \(h_{B,s}=(1-\epsilon_{B,s})\delta_0+\epsilon_{B,s}\delta_2\). The two erroneous shifts are distinct and nonzero for \(d\ge3\), and diagonal noisy POVMs realize these laws. The construction works separately in both settings. For equal caps the sharp lower score is \(2(1-\epsilon)^2\). The always-guaranteed dimension is \(\max(1,\lceil d(2(1-\epsilon)^2-1)\rceil)\), using strict inequalities for exclusion of a given \(k\).

At \(d=61,\epsilon=7/1000\), the sharp lower score is \(986049/500000=1.972098\). It lies strictly between \(1+59/61\) and \(1+60/61\). On a maximally entangled input **at least 60 of 61 levels** are therefore certifiable by this score. Calibration error on a receiver means the average over its actual measurement on the \(d\) ideal basis states. This statement is a probability-level prediction for a specified input. An experimental claim would need actual measured scores and confidence bounds.

For comparison, [Moreno et al.](https://arxiv.org/abs/2606.20396) demonstrated severe false positives in the unprotected protocol. [Damböck, earlier Commons submission #413](https://github.com/OpenRSI-Foundation/physics-commons/issues/413), obtained a guarantee of at least 21 at the same \(d,\epsilon\) using a nonlinear statistic of the original measurements, without the trusted randomizers required here. The two guarantees apply to different devices or controls. A shared local random seed also need not implement the independent protocol. For example, two fixed detectors always outputting label zero, subjected to identical ideal label shifts on both arms, always give matching corrected outcomes, even on a product state. This counterexample illustrates the independence condition without a small-error premise.

## 3. Inverting calibrated shifts

For each setting let \(p\) denote the ideal law of the difference \(a-b\). The observed law is \(r=h_A*\check h_B*p\), where \(\check h(t)=h(-t)\) and \(*\) is cyclic convolution. If \(h(0)\ge1-\epsilon>1/2\), write \(h=h(0)\delta_0+b\). The convolution Neumann series after division by \(h(0)\) gives
\[
 \|h^{-1}\|_1\le [h(0)-\|b\|_1]^{-1}\le(1-2\epsilon)^{-1}.
\]
For calibrated probability laws \(\hat h_A,\hat h_B\) with \(\|\hat h_i-h_i\|_1\le u_i\) and observed \(\|\hat r-r\|_1\le v\), deconvolve \(\hat r\) using the two estimated inverses. Young's inequality and \(\|p\|_1=1\) give
\[
\|\hat p-p\|_1\le
\frac{v+u_A+u_B}{(2\hat h_A(0)-1)(2\hat h_B(0)-1)}
\]
whenever the two estimated zero masses exceed \(1/2\). Indeed, subtract \(\hat h_A*\check{\hat h}_B*p\) from \(\hat r\) before inversion and bound the two kernel error terms separately. With exact 0.7% calibration caps the worst joint inverse norm bound is \(1/(0.986)^2<1.029\). Error intervals for estimates must be supplied by the experiment. If a trusted randomizer deviates from its ideal channel by at most \(\eta\) in half diamond norm uniformly over seeds, its contribution to an individual match probability is at most \(\eta\) by trace-distance contraction. Adding the two arms' bounds in each setting gives a conservative allowance in the null threshold.

For the 61-level example, if every arm and setting has a common additional randomizer uncertainty \(\eta\), the null score can increase by \(4\eta\) and the guaranteed Bell-input score can decrease by \(4\eta\). Thus a sufficient additional tolerance for retaining the 60-level probability guarantee is \(\eta < [1.972098-(1+59/61)]/8\), about \(0.000611\) in half diamond norm. This calibration of active controls is separate from the 0.7% mean readout cap.

## 4. Necessary error for a perfect false positive in the original protocol

This last proposition concerns the original four POVMs with no randomization. If a separable state reaches \(S=2\), then a product pure state in a separable decomposition reaches it: both setting scores are at most one. A product distribution attaining perfect matching must have deterministic equal labels on the two sides. On either arm write its local input as \(\psi\) and its deterministic target label as \(a\) in the first setting, \(b\) in the second. For \(j\ne a\), \(E_j\psi=0\) and \(0\le E_j\le I-|\psi\rangle\langle\psi|\). Summing the individual calibration defects gives
\[
 d\epsilon\ge\sum_{j\ne a}|\langle j|\psi\rangle|^2=1-|\langle a|\psi\rangle|^2.
\]
The second setting gives \(d\epsilon\ge1-|\langle f_b|\psi\rangle|^2\). The largest eigenvalue of \(|a\rangle\langle a|+|f_b\rangle\langle f_b|\) is \(1+1/\sqrt d\), so a necessary condition for such a perfect false positive is \(\epsilon\ge(1-1/\sqrt d)/(2d)\). We claim neither sufficiency nor an exact separability threshold for the original POVMs.

## 5. A finite-count decision rule for the randomized experiment

Choose between the two bases with a fresh fair coin after state preparation and record every trial. If the conditional state on each trial has Schmidt number at most \(k\), the conditional match probability is at most \(p_0=(1+k/d)/2\). This still holds when preparations and fixed-per-trial device descriptions depend on previous recorded trials, provided the fresh seeds and setting satisfy the original independence assumptions. For any fixed \(p_1\in(p_0,1)\), with \(M_n\) matches in \(n\) trials put
\[
 E_n=(p_1/p_0)^{M_n}\big((1-p_1)/(1-p_0)\big)^{n-M_n}.
\]
The conditional expected multiplicative increment is at most one under the null, since it increases with match probability and equals one at \(p_0\). Thus a fixed-sample rejection when \(E_n\ge20\) has false-certification probability at most 5% by Markov's inequality. The same bound holds for the first crossing by the nonnegative supermartingale maximal inequality. The independence assumptions concern the devices' response to the current trial's seeds, not stationarity across past trials.

For \(d=61,k=59,p_1=0.986049,n=100000\), the fixed-sample criterion is **at least 98505 matches**. No such observations are claimed here. If every trial has conditional match probability at least \(p_1\), failure to meet that cutoff has probability less than 0.027. For \(r=98504/100000<p_1\) the exponential-moment bound is \(\Pr(M_n\le nr)\le\exp[-nD(r\Vert p_1)]\), with \(D\) the binary relative entropy. It follows by iterating the conditional bound for \(e^{-\lambda M_n}\) and optimizing over \(\lambda>0\). Failures, losses and any excluded outcomes require an explicit experimental model before applying this prediction to photonic counts.

## Verification and scope

The [verification script](verify.py) checks full matrix-valued randomization against independent channel predictions, sharp examples, and the stated constants. [Lean lemmas](Witness.lean) verify auxiliary score arithmetic and the calibrated bound. The general question also requests an experimental implementation. The registered Lean milestone concerns the sharp threshold of the original, unsymmetrized sum. This submission gives a modified protocol and an ancillary necessary condition for the original and requests mathematical review.
