# A quantitative diffusion law for the first moment

Assume the focusing condition of [Theorem 1](proof.md). Fix $0<\alpha<1$ (for example $1/2$), choosing the threshold small enough for this exponent. Let a bar denote spatial convolution at **fixed unit radius** with a nonnegative smooth unit-mass kernel supported in the unit disk. Put $\Phi(s)=-\log(1-s/2)$. We show
$$
 \|J(t)+\nabla\Phi(\bar\rho(t))\|_\infty
 \le C_\alpha K\, t^{-(1+\alpha)/2},\qquad t\ge4. \tag{1}
$$
The estimate is absolute. It need not be a relative error where the flux is small. The constitutive function agrees with the formal two-dimensional disordered limit of Degond, Frouvelle and Liu [DFL, Theorem 4.1]. The claims here concern error control and convergence under initial focusing bounds.

## A fixed observation radius

Define $E=\langle(e_\theta\otimes e_\theta-I/2)f\rangle$. The first two exact moment equations are
$$
 \partial_t\rho+\nabla\cdot J=0,\qquad
 \partial_tJ+(1-\rho/2)J=-\tfrac12\nabla\rho-\nabla\cdot E-EJ .
$$
Indeed the mean of $e^\perp\otimes e^\perp f$ is $\rho I/2-E$. By Section 4 of the proof, for $t\ge2$, the supremum of $J,E$ is $O(Kt^{-1/2})$, their spatial differences at distances at most one are $O(Kt^{-(1+\alpha)/2})$, and the corresponding differences of $\rho$ are $O(K t^{-\alpha/2})$. All constants below may depend on the fixed kernel. In particular
$$
 \|\nabla\bar E\|_\infty+\|\partial_t\bar\rho\|_\infty+
 \|\partial_t\nabla\bar\rho\|_\infty\le C Kt^{-(1+\alpha)/2}.
$$
For the last two terms use the continuity equation and the zero integral of the first and second derivatives of the kernel against $J$. Similarly $\|\nabla\bar\rho\|_\infty\le CKt^{-\alpha/2}$. In the averaged second equation the discrepancy $\overline{\rho J}-\bar\rho\bar J$ is bounded by $C K^2 t^{-(1+\alpha)/2}$ using just the density differences. The product $\overline{EJ}$ is $O(K^2/t)$.

Set $a=1-\bar\rho/2\ge1/2$. Thus $V=\bar J+(2a)^{-1}\nabla\bar\rho$ solves $\partial_t V+a V=O(K t^{-(1+\alpha)/2})$ uniformly in space. Both time derivatives introduced by differentiating the comparison flux obey this bound by the preceding estimates. Integrate at each point from $t/2$ to $t$. The initial contribution is $O(K e^{-t/4})$, and the right side has bounded exponential convolution. Finally $\|J-\bar J\|_\infty\le C K t^{-(1+\alpha)/2}$, proving (1).

## Macroscopic convergence without prepared angles

Let a family of smooth compactly supported data have common upper bound $K_0$ on the focusing quantity, below the threshold above. For $0<\epsilon\downarrow0$ set
$$
 u^\epsilon(\tau,X)=\rho^\epsilon(\tau/\epsilon^2,X/\epsilon),\qquad
 j^\epsilon(\tau,X)=\epsilon^{-1}J^\epsilon(\tau/\epsilon^2,X/\epsilon),
$$
where the superscript on the right denotes the corresponding microscopic solution. Assume only that $u^\epsilon(0)$ converges locally weakly as measures to $u_0$. The masses on unit microscopic disks at time zero are bounded by $CK_0$ from $K_1$ (the integrand weight is bounded below there). By coverings the limiting measure has density bounded by $CK_0$. This argument uses no uniform total mass.

Then $u^\epsilon$ converges locally uniformly for $\tau>0$ to the unique small bounded solution with this initial trace of
$$
 \partial_\tau u=\Delta\Phi(u),\qquad u(0)=u_0.
$$
The fluxes converge in distributions to $-\nabla\Phi(u)$, and in fact locally uniformly away from zero, as shown below. For $\tau\ge4\epsilon^2$ the quantitative estimate reads
$$
 \|j^\epsilon+\nabla_X\Phi(\eta_\epsilon*u^\epsilon)\|_\infty
 \le C K_0 \epsilon^\alpha\tau^{-(1+\alpha)/2}.
$$
Here $\eta_\epsilon$ is the observation kernel rescaled to radius $\epsilon$.

To verify compactness, on every positive compact time interval both $u^\epsilon,j^\epsilon$ are uniformly bounded for small $\epsilon$, and their spatial differences over $h$ are bounded by $C(|h|+\epsilon)^\alpha$. For $u^\epsilon$ use the exact continuity equation after convolution at scale $b\ge\epsilon$. The convolution error is $O(b^\alpha)$ and the time derivative is $O(b^{\alpha-1})$ by the spatial difference bound on $j^\epsilon$. This gives asymptotic equicontinuity by taking $b=\max(\epsilon,\sqrt{|\Delta\tau|})$ locally. Thus along subsequences $u^\epsilon$ converges locally uniformly at positive times. The flux estimate identifies the distributional limit. In fact at fixed $b>0$ convolving that estimate with a smooth kernel of radius $b$ gives local uniform convergence of the smoothed fluxes, moving the derivative onto this last kernel. Then their difference from the unsmoothed fluxes is at most $C(b+\epsilon)^\alpha$. Letting $b$ decrease gives the asserted local uniform convergence.

The initial trace passes by testing the exact continuity law. Up to time $\epsilon^2$ unit microscopic speed gives macroscopic displacement at most $\epsilon$, with uniformly bounded mass on each enlarged compact region by the disk estimate. On this first interval we also have $|j^\epsilon|\le u^\epsilon/\epsilon$. Its integral on any fixed compact spatial set over $0\le\tau\le\epsilon^2$ is therefore $O(\epsilon)$ by the same mass bound. After that the flux is bounded by $CK_0/\sqrt{\tau}$, integrable at zero. This excludes a distributional flux concentration at the initial time. The bound $\|u^\epsilon\|_\infty\le CK_0$ for $\tau\ge\epsilon^2$ passes to the limit.

For uniqueness take two such limits and set $w=u_1-u_2$, $z=\Phi(u_1)-\Phi(u_2)$. Then $w_\tau=\Delta z$, $wz\ge c w^2$ and $|z|\le C|w|$ on this bounded subcritical interval. With $q=(1+|X|^2)^{-2}$, $U=qw$ and $Z=qz$,
$$
 \partial_\tau U=\Delta Z-2\nabla\cdot(Z\nabla\log q)+Z\Delta q/q .
$$
Pair with $(1-\Delta)^{-1}U$. The Laplacian contributes $-\int U Z+\int Z(1-\Delta)^{-1}U$. The other terms and this last remainder are bounded by $C\|U\|_2\|U\|_{H^{-1}}$ since the coefficients are bounded. Hence $\partial_\tau\|U\|_{H^{-1}}^2\le C\|U\|_{H^{-1}}^2$. The pairing follows by time mollification on interior intervals and passage in $L^2$ for $U,Z$ (or by the Hilbert triple $L^2,H^{-1},H^{-2}$). At zero the weighted differences tend strongly to zero in $H^{-1}$ by local compactness of the embedding for compactly supported $L^2$ functions, the common weak trace and uniformly small weighted tails. This proves uniqueness and removes the subsequence.
