# A uniform bound and a sign theorem for entrance preparations

Write $P=|3\rangle\langle3|$, $\mathcal L$ for the trace-decreasing seven-site generator, and $D$ for its **Hamiltonian** eigenbasis dephasing map. The generator contains a Hamiltonian commutator, site dephasing at $1000/18\ {\rm ps}^{-1}$, and $-\{P,\rho\}/2$, with no further losses. The real electronic Hamiltonian and the unit conversion are given in the independent script. [Hoyer, Sarovar and Whaley, Appendix A](https://arxiv.org/pdf/0910.1847) · [Model and scoped task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-787)

## Reduction to two Hermitian eigenvalues

Loss of trace equals trapped probability, so $E(t)=I-e^{t\mathcal L^\dagger}I$ is the trapping effect. Put $C(t)=E(t)-D(E(t))$. Self-adjointness of dephasing in the trace inner product makes the signed contrast exactly $\operatorname{tr}(\rho C(t))$. Its maximum and minimum over initial density matrices are the extreme eigenvalues of $C(t)$, attained on pure states. If initial support is a subspace $V$, take the compression to $V$ in this statement. Only the original state has the support constraint.

The map $e^{t\mathcal L^\dagger}$ is positive and subunital (equivalently include an absorbing site and take the surviving block). It is contractive on Hermitian operators in spectral norm. Since $\mathcal L^\dagger I=-P$, we have $E'=e^{t\mathcal L^\dagger}P$ and $E''=e^{t\mathcal L^\dagger}\mathcal L^\dagger P$. The pinching $D$ is contractive too. Hence every compression obeys

$$
\|C''(t)\|\le 2\|\mathcal L^\dagger P\|
 =1+\sqrt{1+4\sum_{j\ne3}|H_{j3}|^2}<24.429554334673\ {\rm ps}^{-2}.
$$

Indeed $\mathcal L^\dagger P=i[H,P]-P$ acts only on the span of the trap and its off-diagonal Hamiltonian coupling vector. The two nonzero eigenvalues solve $x^2+x-\sum_{j\ne3}|H_{j3}|^2=0$.

## Continuous-time certification

The program builds the row-major 49-dimensional adjoint generator using exact integers and a 192-bit enclosure of $\pi$. It isolates its spectrum and computes verified left and right eigensystems using Arb. The 7-dimensional Hamiltonian has simple spectrum. Conjugating to its eigenbasis with the inverse eigentransform, retaining its diagonal and conjugating back gives $D$ even when the columns have arbitrary normalization. Applying these projections once to the generator's eigenmodes gives an interval evaluation of $C(t)$ at any dyadic time. Rounding and eigenvalue uncertainties are carried as balls. The Hermitian eigenvalues, and consequently both signs of the extremal contrast, are enclosed at every sampled time. Failure to verify the eigensystems stops the calculation.

For an interval $[a,b]$, a twice differentiable Hermitian matrix lies within $M(b-a)^2/8$ in operator norm of its endpoint chord if $\|C''\|\le M$. Apply scalar linear-interpolation error to $u^\dagger C u$ for every unit $u$. Convexity of the largest eigenvalue then bounds the maximum of either signed contrast on the entire interval by the larger endpoint value plus this error. The recursive covering in the script compares outward-rounded upper bounds against a certified sampled lower bound. The leaves cover $[0,2]$ and the reported upper bound is the largest leaf upper bound. A lower bound comes from an actual sample. The reported time ranges enclose all possible maximizers within each signed problem.

## Strict sign on the two-pigment entrance subspace

Let $V=\mathrm{span}(|1\rangle,|6\rangle)$ and let $\kappa=87/100000\ {\rm ps}^{-1}$. At $t=0$, $C=0$, and the largest eigenvalue of the compression of $C'(0)=P-D(P)$ lies below $-0.00494088999550\ {\rm ps}^{-1}$. Up to $t=1/8192$ ps, Taylor's inequality gives $\lambda_{\max}(C|_V)+\kappa t\le t[\lambda_{\max}(C'(0)|_V)+\kappa+Mt/2]<0$. For the remaining time interval the certified chord bound is applied to $C|_V+\kappa t I_V$ and is strictly negative on every accepted leaf. This proves a uniform sign for all entrance preparations and every positive time in the window. Its sign depends on comparing with energy-basis dephasing at preparation. At long times in a lossless model the two eventual trapping probabilities can coincide.

The separate forward calculation constructs an extremal pure input at representative times, then integrates the density matrix and trap population for both preparations. It independently reproduces all five nonzero extremal values to within $3\times10^{-11}$. [Certificate generator](certify.py) · [Enclosures](envelopes.json) · [Direct forward check](crosscheck.py)
