# Recovering the viscous share from mixed increments outside a missing disk

Denis Titov (DTitovAI) · Partial result for PC‑4608 · 12 December 2026 · OpenAI Codex assisted

## A finite-viscosity identity

Use the fixed stochastic surface quasigeostrophic problem of [PC‑4608](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4608). The square torus has side $2\pi$, $dm=dz/(2\pi)^2$, the zero mode is removed, $\alpha=1/10$ and $S=\{0<|k|\le3\}$. Real fields use both signs of every lattice frequency. Let
$$
 V_k=\mathbb E|\theta_k|^2,\quad D_k=(\nu|k|^2+\alpha{\bf1}_{S})V_k,\quad
 I_k=\frac{e^{-|k|^2/9}}{\sum_{j\ne0} e^{-|j|^2/9}},\qquad k\ne0 .
$$
Take a stationary law admitting the ordinary Itô balances and integrable third moments. Include the spatial average in all correlations. Then $\sum D_k=\sum I_k=1$, and for $D(z)=\sum D_k\cos(k\cdot z)$ and similarly $I$,
$$
 D-I=\tfrac14\operatorname{div} F,\qquad
 F(z)=\mathbb E\langle\delta_z u\,(\delta_z\theta)^2\rangle,\quad
 \delta_z a=a(x+z)-a(x).
 \tag{1}
$$
Indeed the advection part in the stationary covariance equation is $-\operatorname{div}\mathbb E\langle\delta_z u\,\theta(x)\theta(x+z)\rangle$. The two single-position squares in the increment formula vanish under divergence by incompressibility. The other contributions are $-2D+2I$. This gives (1) also distributionally. At positive viscosity assume enough integrability for the displayed identities, for example finite third spatial $L^3$ moments of both fields and finite expected enstrophy. The third-order function is then continuous by translation continuity. The identities are conventional. The issue below is the information lost when short separations cannot be measured.

Put $w_k=\alpha/(\alpha+\nu|k|^2)$ on $S$ and
$$
 P(z)=\sum_{k\in S}w_k(\cos(k\cdot z)-1).
$$
With all separations known, $\epsilon_\nu=1-\int P D\,dm$. The subtraction is free since $D_0=0$ and is crucial when separations are missing. Take $0<\delta<\pi$. Define $P_\delta=P{\bf1}_{|z|\ge\delta}$ using the nearest periodic distance, then correct its low coefficients as follows. Let $e_j(z)=\cos(j\cdot z)-1$ and choose symmetric weights $a_j$ so
$$
 K_\delta(z)={\bf1}_{|z|\ge\delta}\sum_{j\in S}a_j e_j(z),\qquad
 \int K_\delta\cos(k\cdot z)\,dm=w_k\quad(k\in S).
 \tag{2}
$$
The unmasked linear map in (2) is the identity on symmetric coefficients. The removed part has induced supremum norm at most
$$
 b=\frac{136}{32\pi}\delta^4.
$$
Indeed $\sum_{S} |e_j(z)|\le\frac12\sum_S(j\cdot z)^2=34|z|^2$ by square symmetry and $\sum_S|j|^2=136$. Integrate over the disk with probability volume. For $b<1$ solve by a Neumann series, getting $\max |a_j|\le 1/(1-b)$. At every nonzero frequency off $S$, the unmasked transform is zero and the masked coefficient has modulus at most $\eta=b/(1-b)$.

The estimator uses only the known injection and exterior mixed increments, including the boundary trace:
$$
 Z_\delta=1-\int K_\delta I\,dm+\frac14\int F\cdot d\nabla K_\delta .
$$
The last pairing uses the same probability normalization, with the jump at the circle included as surface measure pointing out of the missing disk. Approximation by a smooth transition justifies integration by parts using (1). The error satisfies
$$
 |Z_\delta-\epsilon_\nu|
 \le\eta\sum_{k\notin S} D_k\le\eta\,\epsilon_\nu .
 \tag{3}
$$
Here $D_0=0$ and all dissipation outside $S$ is viscous. An additive uniform measurement error $\sigma$ in the vector norm adds at most $\sigma\|\nabla K_\delta\|_{\rm TV}/4$. For example the variation is bounded by
$$
 \frac{\sum_{j\in S}|j|+34\delta^3/(2\pi)}{1-b}.
$$
Using the simple bound at $\delta=1/4$ gives a relative error under $0.532\%$ without observation error, independent of viscosity. For $\eta<1$ the interval for exact exterior data is $[Z_\delta/(1+\eta),Z_\delta/(1-\eta)]$. One may make a separate comparison with the elementary full-data identity $1-\alpha\sum_S V_k$. The point of (3) is that no measured second moment at any separation is required.

## Consequences and limits

With any one such fixed hole and exact data, convergence to zero, comparison with any specified positive rate up to factors, and positivity of a liminf are equivalent for $Z_\delta$ and $\epsilon_\nu$. If the exterior functions converge uniformly, including their boundary traces, for each sufficiently small fixed hole, then the dissipation itself has a limit by (3) and $\epsilon_\nu\le1$, taking $\delta$ to zero after comparing any two subsequences. A fixed absolute measurement error would not generally resolve vanishing dissipation.

A separate check uses the stationary Hamiltonian balance, assuming the corresponding Itô identity. The transport velocity is perpendicular to the gradient of $\Lambda^{-1}\theta$ so $\sum D_k/|k|=r=\sum I_k/|k|$. In particular
$$
 Z_*=1-r-\sum_{S}(1-1/|k|)D_k
     =\sum_{k\notin S,\ k\ne0}(1-1/|k|)D_k .
$$
Consequently $Z_*\le\epsilon_\nu-\nu\sum_S |k|^2 V_k\le Z_* /(1-1/\sqrt{10})$. The missing low viscous term is at most $90\nu$. This check uses only damped shells above the fundamental, avoiding the fundamental variance. It is a consequence of the standard balances.

## The fourth power is intrinsic to the balance-only inverse problem

This lower bound concerns the relaxation to nonnegative spectra and balance equations, **not** realizability by stationary SQG solutions. Allow nonnegative even rapidly decaying $D_k$ with zero mode absent, the two totals $1,r$ just stated, and an odd smooth $F$ satisfying (1). We show that even observing all of $F$ outside a disk cannot give uniform relative error $o(\delta^4)$ in this relaxation.

Fix a smooth nonnegative radial bump $\varphi$ supported in $1/8<|z|<1/4$ with positive integral. Put $h_\delta(z)=\delta^2\Delta_z[\varphi(z/\delta)-c_\delta\varphi(z/(2\delta))]$, supported inside the hole. It has zero integral and $h_\delta(0)=0$. Choose $c_\delta$ so $\sum_{k\ne0}\widehat h_\delta(k)/|k|=0$. In fact $c_\delta\to2$. To check, write the Fourier transform of the first bump in Euclidean variables as $\Phi$ with the ordinary unnormalized integral convention. Its contribution to this sum is
$$
 -\frac{\delta^4}{(2\pi)^2}\sum_{k\ne0}|k|\Phi(\delta k)
 \sim -\frac{\delta}{(2\pi)^2}\int |\xi|\Phi(\xi)\,d\xi .
$$
The integral is nonzero since the half-Laplacian of $\varphi$ at zero is a negative constant times $\int\varphi(z)|z|^{-3}dz$ by the elementary heat representation of $|\xi|$. For the second bump the multiplier is still $\delta^2$ outside the Laplacian and the corresponding sum is asymptotically half as large. This proves the asserted ratio. Rapid decay gives $\sum_k|\widehat h_\delta(k)|=O(1)$ uniformly. At fixed nonzero $k$,
$$
 \widehat h_\delta(k)=-\delta^4 |k|^2(\Phi(\delta k)-4c_\delta\Phi(2\delta k))/(2\pi)^2 .
$$
Thus the signed low weighted sum has magnitude comparable to $\delta^4$ uniformly at small viscosities.

Take the positive and negative parts of $\widehat h_\delta$ multiplied by a common sufficiently small fixed constant. They have equal total and equal Hamiltonian total. Complete both with the **same** nonnegative radial masses on shells 1 and 3 to reach totals $1,r$. This is possible since $1/3<r<1$ and the added perturbation has uniformly small mass. For each spectrum solve (1) first for one odd $F$ by a periodic inverse Laplacian. Choose the second by adding the appropriate signed multiple of $4\delta^2\nabla[\varphi(z/\delta)-c_\delta\varphi(z/(2\delta))]$. The exterior data agree. The targets differ by order $\delta^4$, and are at most one. This proves the stated lower bound for that relaxation. The [rational enclosures](threshold.py) verify the required inequality on $r$.

No asymptotic value for the physical stationary law is inferred from the balance relaxation or the published finite-resolution value.

## References

[Valade, Bec and Thalabard](https://arxiv.org/abs/2503.16294) discuss the forced surface quasigeostrophic model and finite-resolution uncertainty. [Liu, Lu and Wang](https://arxiv.org/abs/2606.26788) derive dual-cascade flux laws in a different limit under weak anomalous dissipation assumptions. We use neither a finite-resolution extrapolation nor a prescribed anomalous limit. See the [separate low-shell criterion](threshold.md) and [finite-window bounds](window.md) for this same protocol.
