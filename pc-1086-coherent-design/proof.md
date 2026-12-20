# Joint coherent sensing by one finite moment and covariance test

Denis Titov · Independent researcher · [PC-1086](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1086)

## 1. Question and statistical experiment

Given a passive coupled-mode device, specified input and detected ports, and $N>0$ incident mean photons, which covariance matrices can be reached when estimating $p$ small real parameter changes together? We use local unbiasedness at a specified operating point. The device is linear, frequency preserving and time invariant, with unexcited loss ports in vacuum. There is a phase reference. The budget is for photons incident on the sensor. Unmeasured outputs are discarded. We allow coherent input amplitudes in independently labelled modes, including repeated frequencies, and arbitrary joint output POVMs with regular finite-variance estimators. A mode at a real frequency denotes the usual ideal stationary channel, as in [#2925](https://github.com/OpenRSI-Foundation/physics-commons/issues/2925). [Pulses](pulses.md) gives the distinct exact test for square-integrable waveforms.

For the finite resonant model, for example, write
$$
 A(x)=\Pi C [I-2i W^*(xI-H_{\rm eff})^{-1}W],\quad
 H_{\rm eff}=H-i(WW^*+\Gamma),\quad H=H^*,\quad\Gamma\succeq0 .
$$
Here $C$ is unitary and $\Pi$ selects detected outputs. Input restriction is allowed. Any matrices may vary smoothly with the parameters, subject to passivity. Only the **detected** transfer derivatives enter. At the working point set
$$
 D_j(x)=2\partial_j A(x)=P_j(x)/q(x),\qquad j=1,\ldots,p .
$$
Use any common scalar denominator, with no real zeros after cancellations, and polynomial numerator matrices of size (outputs) by $b$ (inputs). Write $d$ for the largest degree including $q$. For a strictly stable $m$-mode model the squared characteristic polynomial works, with $d\le 2m$. The same test applies to any such rational derivatives. We require a differentiable statistical model, including at an exceptional point. A pole on the probing axis without a removable derivative is outside the regular model.

The result specifies the **entire** attainable covariance region, including singular complex tangent Grams. It treats the coherent, local question. It imposes no restriction to two parameters, resonance, normal dynamics, lossless internal modes or simultaneous attainability of separate quantum Fisher bounds.

## 2. The finite test

Use Hermitian $b$-by-$b$ variables $M_0,\ldots,M_{2d+2}$, a real unrestricted $p$-by-$p$ matrix $Y$ and the candidate real symmetric covariance $V$. Define a real-linear evaluation, extended complex linearly in the polynomial,
$$
 \mathcal L\left(\sum_s B_s x^s\right)=\sum_s\operatorname{tr}(B_s M_s),
 \qquad Q_{ij}=\mathcal L(P_i^*P_j).
$$
All polynomial adjoints conjugate coefficients and keep the real variable fixed.

**Theorem 1.** The following are necessary and sufficient:
$$
 H_{d+1}=[M_{i+j}]_{i,j=0}^{d+1}\succeq0,\qquad
 \mathcal L(|q|^2 I_b)=N,\qquad
 \begin{pmatrix} Q&I+iY\\ I-iY^T&V\end{pmatrix}\succeq0. \tag{1}
$$
At most $b(d+1)$ rank-one frequency and input choices, counting repetitions, suffice. They are extracted from the moment solution. At most $p$ added vacuum modes suffice for the receiver. Matrix sizes are $b(d+2)$ and $2p$. Complex Hermitian positivity can of course be represented by real block positivity.

For a weighted sum of variances minimize $\operatorname{tr}(FV)$ for a chosen real weight $F\succeq0$ in (1). Alternatively constrain the entries of $V$ directly. Thus a single semidefinite feasibility problem checks a whole proposed trade-off without sampling the frequency axis or prespecifying a number of spectral lines. This is an existence test over the reals, not a promise of accuracy for a floating point solver at a singular boundary. For real algebraic data one can use exact real quantifier elimination on (1), also to test attainment of an infimum.

## 3. Probe to Gram and back

With input columns $\alpha_l$ at frequencies $x_l$ the stacked tangent columns are $D_j=(D_j(x_l)\alpha_l)_l$. Use
$$
 M_s=\sum_l x_l^s\alpha_l\alpha_l^*/|q(x_l)|^2 .
$$
This gives the first two constraints and $Q=D^*D$. If there are infinitely many labelled modes with finite budget and bounded derivatives, the normalized Gram is a barycenter of the unit-power atoms. A barycenter in finite dimension belongs to the convex hull, even for a nonclosed set. Indeed, in the relative interior of its closure this is immediate by enclosing the point in a small simplex and perturbing vertices. On a supporting hyperplane equality forces the distribution onto that hyperplane, reducing dimension. Ordinary finite convex reduction then suffices. This avoids assuming high frequency moments of the original probe.

Conversely, realize $H_{d+1}$ as the Gram of maps $E_j:\mathbb C^b\to\mathcal K$, so $E_i^*E_j=M_{i+j}$. Work in $\mathcal K_d=\operatorname{span}_{j\le d}\operatorname{ran}E_j$. On the span through $d-1$ prescribe $E_j v\mapsto E_{j+1}v$. This is well defined. In fact
$$
 \left\|\sum_{j<d}E_{j+1}v_j\right\|^2
   =\left\langle\sum_{j<d}E_jv_j,\sum_{j<d}E_{j+2}v_j\right\rangle .
$$
The extra order is used here. The shift is symmetric on its domain by the Hankel equalities. In the orthogonal splitting by domain and complement its first block column has a Hermitian upper block. Complete it by the adjoint off-diagonal and a zero lower diagonal block. The resulting Hermitian operator $T$ satisfies $E_j=T^jE_0$ for $j\le d$, including the trivial $d=0$ case.

For an orthonormal eigenbasis $T e_l=x_l e_l$ put $\alpha_l=q(x_l)E_0^*e_l$. Then
$$
 M_s=E_0^*T^s E_0=\sum_l x_l^s\alpha_l\alpha_l^*/|q(x_l)|^2,\quad 0\le s\le2d .
$$
The unused last two moments need not be reproduced. All frequencies are finite and real. No weight at infinity is substituted for a physical tone. The dimension bound follows. Positivity of $H_d$ alone is unsafe, for instance scalar moments $(1,0,0,0,1)$ make $H_2$ positive but no measure with zero second moment has fourth moment one.

If the frequency variable is required to be nonnegative add $[M_{i+j+1}]_{i,j=0}^{d}\succeq0$. In the same construction the prescribed upper diagonal block $A$ is positive. A vector in its kernel also has zero pairing with every degree through $d$ in this additional positive form. Consequently the lower block $B$ of the prescribed column kills $\ker A$. Complete with $BA^\dagger B^*$ instead of zero, with $\dagger$ here denoting the Moore–Penrose inverse. This makes $T$ positive. Conversely every nonnegative design satisfies the additional condition. A compact frequency band $[a,b']$ can instead be treated via $x=(a+b's^2)/(1+s^2)$ on the real line, plus a freely weighted positive input matrix at the omitted endpoint $b'$. Clear denominators first. Apply the size bound to the new degrees, with up to $b$ more endpoint columns.

## 4. Gram to receiver and back

Vacuum loss and passive scattering leave a product of coherent states, also after discarding ports. Displace the detected working-point state to vacuum and choose its phase horizontally at that point. The derivatives then lie in the one-photon subspace and are the columns of $D/2$, by the first-order coherent-state expansion.

Dilate any measurement to commuting real estimators on a larger space. Let $X_j$ be the centered estimator acting on the dilated state vector. Then $X^*X=V$ is real and $\operatorname{Re} D^*X=I$ by local unbiasedness, with $D$ embedded by the dilation. For continuous outcomes this uses the square-integrable centered functions in a projection-valued dilation and the usual local score identity (regularity of differentiation of the means). Hence the last block of (1) is a Gram matrix. This is the pure-state measurement argument also used in [Matsumoto](https://arxiv.org/abs/quant-ph/9711008) and [#2925, Theorem 1](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-001086-non-hermitian-sensor-limits/proof.md).

Conversely factor that block as a Gram matrix. The first $p$ vectors have exactly the synthesized probe Gram and can be isometrically identified with $D$, including when complex dependent. The remaining columns $X$ can have components perpendicular to the physical modes. Embed those components into at most $p$ vacuum modes. Since $X^*X=V$ is real, the quadratures $X_j^*a+a^\dagger X_j$ commute and have covariance $V$ in the coherent state. Their mean derivatives are the identity. These quadratures can be read by orthonormalizing their columns with the real $V^{-1/2}$ and linearly recombining homodyne data after subtracting the nominal means. Indeed $V$ is positive definite since $Xc=0$ for real $c$ implies $c=0$. This proves sufficiency.

The same test is a converse for finite classical feedback among fresh coherent probes measured at each stage with only a classical record retained. At a fixed history use the local score as an estimator. Its covariance and the real cross block both equal the conditional classical Fisher matrix $J_h$, since the score is centered at that point. Apply the Gram argument and average and sum over stages. Scores at different times are orthogonal by conditioning. Thus the summed real cross block and bottom block both equal the total information $J$, and the upper block is a Gram achievable at the expected budget by §3. Regular joint unbiasedness forces $J$ invertible by the score identity. Congruence on the bottom by $J^{-1}$ and adding the positive slack $V-J^{-1}$ yield (1). This extension assumes the budget at the working point, and does not cover coherent recirculation.

## 5. Identifiability and equality

Write $F_Q=\operatorname{Re}Q$. For a fixed design finite covariance exists iff $F_Q\succ0$. Necessity follows from the real part of (1). For sufficiency one can split the signal equally, measure both quadratures on separate halves, then fit the real linear tangent model. This yields $2F_Q^{-1}$. Equivalently take the columns $D F_Q^{-1}$ in the physical space and their entrywise conjugates in vacuum. Their total Gram is $2F_Q^{-1}$.

The lower matrix bound $V\succeq F_Q^{-1}$ follows from the real Gram. Equality forces $X=D F_Q^{-1}$ by real orthogonal projection and hence requires $\operatorname{Im}Q=0$. This condition also suffices. Simultaneously matching every **single-parameter** variance with the other parameters known further requires $F_Q$ diagonal. Matching individually optimized probes requires the same design to maximize every diagonal information as well. All these conditions can be tested before building the receiver.

Across all designs identifiability is exactly real linear independence of the polynomial matrices $P_j$. If a real combination vanishes, all probes miss it. Conversely illuminate each input basis vector at $d+1$ distinct real frequencies with positive budget shares. Polynomial interpolation leaves no real null direction. The [exceptional-point analysis](exceptional.md) gives the limiting law and explicit examples.
