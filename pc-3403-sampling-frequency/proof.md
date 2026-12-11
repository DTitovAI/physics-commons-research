# A drift-frequency obstruction to sampled quantum feedback

Denis Titov · Independent researcher

The [public question PC‑3403](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3403) asks for a sampling bound in terms of the measurement strength, feedback gain and nominal continuous-time convergence rate. Here the feedback is applied to the exact posterior from bin-integrated homodyne data. We use mean target infidelity as the convergence metric. With all three parameters fixed, ordinary sample-and-hold feedback admits no positive system-independent safe period. The examples below also distinguish failure of an exponential estimate from actual failure to converge. For the same family we give a frequency-dependent sufficient bound and an interpolation that compensates the frequency.

## Model and nominal rate

Let \(X,Y,Z\) be the Pauli matrices, with \(Z|0\rangle=|0\rangle\), and let \(w=x+iy,\ z=\langle Z\rangle,\ V=(1-z)/2\). Thus \(|w|\le1\) and \(|w|^2\le4V(1-V)\). Use damping \(L_-=\sqrt{\gamma}|0\rangle\langle1|\), a homodyne observation of \(L_m=\sqrt{\kappa}\,Z\) with efficiency one, and the drift Hamiltonian \(\Omega Z/2\). The feedback Hamiltonian for an estimated state \((x,y,z)\) is \(k(yX-xY)/2\), \(k\ge0\). Use the Lindblad convention \({\cal D}[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2\). Write
\[
d=\gamma/2+2\kappa,\qquad a=-d+i\Omega,\qquad \gamma>0 .
\]
With continuously updated feedback the drift of \(V\) is \(-\gamma V-k|w|^2/2\). The homodyne innovation is a martingale with bounded coefficient. Hence \(\mathbb E V_t\le e^{-\gamma t}V_0\). For a diagonal initial state the conditional state stays diagonal, and equality holds in expectation. The sharp uniform nominal rate in this metric is exactly \(\gamma\), for every \(\Omega\). The measurement strength \(\kappa\) and the gain \(k\) are fixed as \(\Omega\) varies.

## Conditional evolution during a bin

At \(t_j=jh\), take the exact posterior conditional on the observed bin increments up to \(j\), and hold its command through the next bin. Conditional on that past, denote the *mean* Bloch variables during the bin by \(w(s),z(s)\), initially \(w_0,z_0\). Integrating the conditional instrument over the new record gives the trace-preserving master equation. Equivalently one takes a conditional expectation of the full-record stochastic master equation with its now predetermined command. By the tower property the conditional mean of the next binned posterior is the endpoint of this equation. The equations are
\[
 \dot w=aw-kw_0 z,\qquad
 \dot z=\gamma(1-z)+k\,\operatorname{Re}(\bar w_0w).
 \tag{1}
\]
In particular \(V\), an affine observable, has conditional mean \((1-z(s))/2\). The argument never identifies a single stochastic posterior with its mean. See [Guilmin, Rouchon and Tilloy](https://arxiv.org/abs/2505.20382) for the exact time-averaged measurement instrument.

## Fast phase rotation defeats a uniform exponential guarantee

Define \(D_h=\int_0^h e^{a(h-s)}\,ds\) and \(M_h=e^{ah}-kD_h\). Integrating (1) gives
\[
 \mathbb E[w_{j+1}\mid{\cal F}_j]= M_h w_j
       +k w_j\int_0^h e^{a(h-s)}(1-z(s))\,ds .
\]
For all physical initial states, \(|w(s)|\le(1+ks)|w_0|\). From (1), positivity, and \(|w_0|^2\le4V_0\), we obtain \(V(s)\le(1+ks)^2 V_0\) for the conditional mean. Thus the absolute remainder in the preceding display is at most \(2kh(1+kh)^2 V_j\), and \(\mathbb E V_j\le(1+kh)^{2j} V_0\).

Start from \(w_0=\epsilon,\ z_0=\sqrt{1-\epsilon^2}\). At fixed \(j\), iteration gives \(\mathbb E w_j=M_h^j\epsilon+O_j(\epsilon^2)\). Because \(4\mathbb E V_j\ge|\mathbb E w_j|^2\), and \(V_0/\epsilon^2\to1/4\),
\[
 \liminf_{\epsilon\to0}\frac{\mathbb E V_j}{V_0}\ \ge\ |M_h|^{2j}.
 \tag{2}
\]
When \(|M_h|>1\), even a local-in-initial-state exponential estimate \(\mathbb E V_j\le C q^j V_0\), with fixed \(C<\infty,\ q<1\), fails. This holds for the directly and efficiently observed qubit. The argument takes the small-perturbation limit separately for each finite \(j\).

Set \(c=3\pi/2\) and \(\Omega=c/h\). Then
\[
 \left|\operatorname{Re}(e^{-ic}D_h)-h\frac{\sin c}{c}\right|
 \le \int_0^h d(h-s)\,ds=dh^2/2.
\]
Hence \(|M_h|\ge1+(k/c-d)h-kdh^2/2>1\) for sufficiently small \(h\), provided \(k>cd\). The measurement is informative and of fixed positive strength even as the unsafe periods tend to zero. For this directly observed model the conclusion here concerns uniform exponential stability in mean infidelity.

## A monitored system that actually fails to converge

For a stronger counterexample use two qubits and target subspace \(|0\rangle\otimes{\mathbb C}^2\). Let the controlled qubit have the same Hamiltonians and damping, with an unobserved dephasing channel \(\sqrt{\kappa}Z\otimes I\). Monitor \(\sqrt{\kappa}I\otimes Z\) efficiently on the second qubit. The feedback uses the reduced first-qubit posterior. For every initial state the continuous-time drift and the uniform bound for \(V\) above still hold, since tracing the measurement noise gives a martingale. Diagonal product states attain the rate. For product initial states the measured subsystem remains independent of the controlled one, so the reduced first qubit follows (1) deterministically. An initial ancillary \(|+\rangle\) gives a genuinely informative, fluctuating record. The distinction between observing the target directly and observing the ancillary degree of freedom matters.

For \(w_0\ne0\) write \(w(h)=F w_0\). By (1),
\[
 F=e^{ah}-k\int_0^h e^{a(h-s)}z(s)\,ds,\qquad
 |F|\ge e^{-dh}-kh .
\]
Also \(|z(s)-z_0|\le(2\gamma+k)s\). For \(z_0\ge9/10\) at the phase \(c=3\pi/2\), projection onto \(e^{ic}\) in the complex plane yields
\[
 |F|\ge 1+\big(0.9\,k/c-d\big)h
             -\tfrac12 k(d+2\gamma+k)h^2.
 \tag{3}
\]
Take \(\gamma=2,\ \kappa=1/2,\ d=2,\ k=12\). For **every** \(0<h\le1/1000\), \(e^{-dh}-kh>0\) and (3) is strictly greater than \(1+0.18h\), using \(\pi<22/7\). No initial nonzero coherence can become zero. If the sampled trajectory eventually stayed in \(z_j\ge0.9\), its coherence would then grow geometrically without bound, contradicting \(|w_j|\le1\).

More generally, the same calculation gives a positive growth margin for every \(z_j\ge z_*>z_c(h)=(c/k)[d+k(d+2\gamma+k)h/2]\). Consequently \(\liminf_j z_j\le z_c(h)\). For **every** product initial state with \(w_0\ne0\), including states arbitrarily near the target, this yields
\[
   \limsup_j V_j \ \ge\ \tfrac12(1-\pi/4-27\pi h/2)>0.085,\qquad 0<h\le10^{-3}.
   \tag{3a}
\]
The right hand side tends to \(0.1073\ldots\) as \(h\downarrow0\) along the indicated family. All model parameters except \(\Omega=3\pi/(2h)\) are held fixed. Thus the three proposed scalar parameters alone guarantee neither asymptotic stability nor a five-percent practical tolerance for zero-order hold. Each particular frequency still admits a sufficiently small safe interval.

## A bandwidth-dependent bound and a compensating control

For either model, put \(B=|a|+k=\sqrt{d^2+\Omega^2}+k\). The integral form of (1), \(|z(s)|\le1\) and \(|e^{as}-1|\le|a|s\) give
\[
 \operatorname{Re}(\bar w_0 w(s))\ge |w_0|^2(1-Bs).
\]
Multiplying the equation for \(V\) by \(e^{\gamma s}\) and integrating gives
\[
 \mathbb E[V_{j+1}\mid{\cal F}_j]\le q(h)V_j,\qquad
 q(h)=e^{-\gamma h}+kB(h-1/B)_+^2.
 \tag{4}
\]
Indeed the additional term is bounded by \(2k\int_0^h (Bs-1)_+\,ds\). Every \(h\le1/B\) preserves the nominal rate. Whenever \(q(h)<1\), \(-\log q(h)/h\) is a certified lower bound on the sampled convergence rate, and (2) separately imposes a necessary condition. Equation (4) also implies almost-sure convergence at the bin boundaries by summability of \(\Pr(V_j>\delta)\) for each \(\delta>0\). For fixed \(\gamma,\kappa,k\) as above the largest *initial interval* of uniformly safe periods has order \(1/|\Omega|\) at high frequency: (4) gives the lower bound, while \(h=c/|\Omega|\) is unsafe. This is an order statement, not a formula for the exact optimal constant.

If \(\Omega\) is known, rotate the already computed transverse control vector by \(R_z(\Omega s)\) during the bin. This uses the sampled posterior and a clock only. In the frame rotating at \(\Omega\) the command is constant, the drift vanishes, \(Z\) is unchanged, and the phase of the damping jump drops out of its dissipator. Target infidelity is invariant. Thus (4) holds with \(B=d+k\) at every frequency. A frequency mismatch leaves the residual detuning in the same argument.

## Exact one-step test for an individual detuning

The simpler bound (4) can be conservative. There is also a sharp one-dimensional variational expression. By covariance around \(Z\), set \(w_0=r\ge0\). At fixed \(r\), (1) is affine linear with constant coefficients, so the output height is \(z(h)=\alpha_h(r)+\beta_h(r)z_0\). Compute \(\alpha,\beta\) by applying the exponential of
\[
 h\begin{pmatrix}
 -d&-\Omega&-kr&0\\ \Omega&-d&0&0\\ kr&0&-\gamma&\gamma\\0&0&0&0
 \end{pmatrix}
\]
to \((r,0,0,1)^T\) and \((0,0,1,0)^T\), respectively, taking their third components. For \(r>0\) the contraction ratio is \(\beta+(1-\alpha-\beta)/(1-z_0)\). Its maximum on \([-\sqrt{1-r^2},\sqrt{1-r^2}]\) is at an endpoint, corresponding to a pure input. Consequently the sharp global ratio is
\[
 q_*(h)=\max\left(e^{-\gamma h},\
 \sup_{0<r\le1,\ s=\pm\sqrt{1-r^2}}\frac{1-\alpha_h(r)-\beta_h(r)s}{1-s}\right).
\]
This gives a necessary and sufficient one-step test \(q_*(h)<1\). It does not equate failure of that test with failure of multi-step stability.

For direct evaluation near the upper pole, put \(m(s)=e^{as}-k(e^{as}-1)/a\), \(K=(1-e^{-\gamma h})/\gamma\) and \(J=(e^{ah}-e^{-\gamma h})/(a+\gamma)\), taking \(J=he^{-\gamma h}\) if \(a+\gamma=0\). For the upper pure input \(V_0=r^2/4+O(r^4)\); the bin bound on \(V(s)\) gives \(w(s)=r\,m(s)+O_h(r^3)\). Integrating (1) yields the exact limiting ratio
\[
 e^{-\gamma h}-2k\,\operatorname{Re}\big[(1-k/a)J+(k/a)K\big].
\]

## Position relative to prior work

Kangqiao Liu derived the conditional perturbative bound \(e^{-\lambda h}+Ch^{3/2}\) under model-dependent regularity assumptions, and a sharp one-step mean-infidelity threshold for the resonant version of this damped, measured qubit. Our statements concern the necessity of an additional scale for a system-independent guarantee, failure of multi-step exponential stability under direct observation, failure of practical stabilization in the monitored extension, and explicit detuned and phase-compensated bounds. The coefficient \(C\) in the earlier general theorem is not assumed uniform in \(\Omega\). We do not claim that frequency compensation is a new control technique. [Liu's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) · [Liu's proof](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/f58bd2067912df64a495191e2b4735f9292d8116/PC-3403/proof.md) · [Control-theoretic review associated with PC‑3403](https://arxiv.org/abs/2609.06111)
