# A localized packet with a provably quartic detection scale

Here is a nondegeneracy check of (4) in [the main proof](proof.md). This example has the full quadratic drift in a finite 3D fluctuating fluid. The reference state is thermal equilibrium at positive noise. It is **not** driven high-Reynolds turbulence. The upper bound on temperature below is sufficient and deliberately conservative.

## 1. Input and observation

Take the $2\pi$ torus with normalized volume and all nonzero wave vectors in the cube $|k|_\infty\le M$. Fix an integer $p\ge 2$, $K=3p+2$, $M=K+p$, $d=K-p$. For $T_j=(p+1-|j|)_+$ set
$$
c_k=(T_{k_1-K}+T_{k_1+K})T_{k_2}T_{k_3},\qquad
a_k=i(k_2,-k_1,0)c_k/Z,\quad Z^2=\sum_k (k_1^2+k_2^2)c_k^2 .
$$
Use the convention $a(x)=\sum a_k e^{ik\cdot x}$. This real divergence-free unit pulse has $|k|\ge d$ and no modes parallel to $\ell=(1,1,0)$. Its envelope before differentiation is the product of three Fejér windows times a carrier. To quantify localization put $H_j=\sum_i T_i T_{i-j}$. Since $H_0-H_1=p+1$ and $H_0$ grows cubically, the rms radius obeys
$$
\langle |x|^2 |a(x)|^2\rangle^{1/2}
\le \frac{\pi}{2d}
\left(\sqrt{(M+1)^2+(p+1)^2}\sqrt{6(1-H_1/H_0)}+\sqrt2\right)=O(1/p).
$$
Use shortest representatives. Indeed $|x_j|\le(\pi/2)|e^{ix_j}-1|$. Parseval turns the sum of squared chord lengths into $\sum_{j,k}|a_{k+e_j}-a_k|^2$ with zero extension. Apply the triangle inequality to differences of the envelope times the linear factor and differences of the linear factor times the envelope. These have unnormalized norms at most $\sqrt{(M+1)^2+(p+1)^2}\sqrt{6(1-H_1/H_0)}\|c\|_2$ and $\sqrt2\|c\|_2$. Finally $Z\ge d\|c\|_2$. This family permits any prescribed small localization length by increasing the physical cutoff in the example. Subsequent weak-amplitude limits hold at **fixed** cutoff.

Use zero applied force and a common initial draw from $N(0,\theta I)$ in real solenoidal coordinates. Each null replica is stationary. The Ornstein–Uhlenbeck part preserves this law. The quadratic vector field is energy-tangent and divergence-free in coefficient space. For an orthonormal real transverse plane-wave basis $e_j$, the trace terms with $(u\cdot\nabla)e_j$ vanish by integration by parts and those with $(e_j\cdot\nabla)u$ vanish because $(e_j\cdot\nabla)e_j=0$. Hence the Gaussian density is invariant by the finite-dimensional forward equation (equivalently by splitting the two invariant flows and localization).

Observe only the scalar difference along
$$
\phi(x)=-\sqrt 2\,\sin(\ell\cdot x)(1,-1,0)/\sqrt2
$$
at delay $s>0$ in coordinates centered on the known initial pulse location. Write this difference as $O$. By translation invariance we may set the center to zero for this calculation. The same law is obtained by using a uniform recorded center and translating the measurement as stated. Fixing $s=4/(\nu d^2)$, for example, attenuates every initial Fourier component in the linear heat evolution by at least the factor $e^{-4}$ in the sense that the remaining amplitude is at most $e^{-4}$ of the input. The low mode has squared frequency 2.

## 2. No linear score, even for a known sign

For every bounded test of $O$ its expectation has a derivative at zero amplitude, linear in $a$, by (2)–(3) of the main proof. The center-conditioned version, or equivalently translation back to zero, gives the same derivative. It is unchanged if the pulse alone is translated by any $h$ with $\ell\cdot h=0$ modulo $2\pi$, since the null dynamics and the pair experiment are translation invariant and $\phi$ is invariant under these translations. Haar averaging over this subgroup retains only wave vectors parallel to $\ell$. None occur in $a$. The derivative vanishes for every test, so $h_1=0$ almost surely. Merely checking the derivative of the mean would be insufficient.

## 3. A strictly positive second-order mean

First compute the deterministic second coefficient at zero background. Write $S(t)=e^{-\nu At}$. Its projection is
$$
m_0=\left\langle\phi\cdot
\left[-\int_0^s S(s-t)B(S(t)a,S(t)a)\,dt\right]\right\rangle .
$$
At the output vector $\ell$ the pressure projection drops out against $(1,-1,0)/\sqrt2$. The real sine coefficient above is
$$
m_0=\sum_k\frac{(k_2-k_1)(2-k_2-k_1)c_k c_{\ell-k}}{Z^2}
\int_0^s e^{-2\nu(s-t)-\nu(|k|^2+|\ell-k|^2)t}\,dt .
$$
This follows by using $i(\ell\cdot a_k)a_{\ell-k}$ in the convolution. On the positive carrier both signed factors are negative, and on the negative carrier they are positive. Their product is at least $(K-2p)(K-2p-2)$. Since $\sum c_kc_{\ell-k}/\sum c_k^2=(H_1/H_0)^2$ and $|k|^2\le D^2=M^2+2p^2$ on the input support, we obtain
$$
m_0\ge m_*=
\frac{(K-2p)(K-2p-2)}{M^2+p^2}(H_1/H_0)^2 e^{-2\nu s}
\frac{1-e^{-2\nu(D^2-1)s}}{2\nu(D^2-1)}>0. \tag{5}
$$

To bound the change at positive noise let $n=(2M+1)^3-1$, $b=2n$ the real dimension, and $C=\sqrt{3} M\sqrt n$. We have $\|B(u,v)\|_2\le C\|u\|_2\|v\|_2$ by the output derivative bound, projection and Fourier Cauchy–Schwarz. Couple perturbations by keeping the same noise **in differentiation only**. Along the null first run let $T(t,r)$ propagate the linearization, and $R(t)=2C\int_0^t\|U_z\|_2\,dz$. Then
$$
\|T(t,r)\|\le e^{R(t)-R(r)},\qquad
\|T(t,r)-S(t-r)\|\le e^{R(t)-R(r)}-1
$$
by Duhamel. The first coefficient is $J(t)=T(t,0)a$. The second is $-\int_0^s T(s,t)B(J(t),J(t))dt$, with no factor of two because this is a Taylor coefficient. Compared with the zero-background integrand, the norm of the difference is at most
$$
C[(e^{R(s)-R(t)}-1)e^{2R(t)}+e^{2R(t)}-1]\le C(e^{2R(s)}-1).
$$
Differentiation of expectations here is legitimate. The finite-dimensional additive-noise solution is pathwise smooth in initial data on finite times by the variational equations and localization. For instance subtract the stochastic convolution to obtain a random ODE whose quadratic self-term cancels in the energy balance, yielding global continuation for bounded starts on each fixed noise path. The same first and second derivative bounds apply along perturbed trajectories with their own $R$. The exponential moment argument in Section 4 of the main proof is uniform for initial shifts in a bounded interval under this Gaussian start. It gives uniform integrability of the derivatives, allowing the integral form of Taylor's theorem in expectation.

By Jensen in time and stationarity, with $\alpha=4Cs\sqrt\theta<\sqrt b$,
$$
\mathbb E e^{2R(s)}\le \mathbb E e^{\alpha |G|}
\le F(\alpha)=e^{\alpha\sqrt b/2}(1-\alpha/\sqrt b)^{-b/2},
\qquad G\sim N(0,I_b),
$$
using $|G|\le \sqrt b/2+|G|^2/(2\sqrt b)$. Therefore a fully specified sufficient range for a nonzero second score is
$$
\alpha<\sqrt b,\qquad Cs[F(\alpha)-1]<m_* . \tag{6}
$$
This range is nonempty at every fixed $p,\nu,s$ by continuity at zero. Indeed the mean coefficient is $\mathbb E_0[O h_2]$ by the density expansion and square integrability. The second run's mean is unchanged. The bound above gives $\mathbb E_0[O h_2]\ge m_*-Cs[F(\alpha)-1]>0$. In particular $I\ge(m_*-Cs[F(\alpha)-1])^2/(4\theta)$ since $\mathbb E_0 O^2\le4\theta$. This proves the quartic case of (4) for this actual low-mode experiment. A sample mean also detects in the regime $N\delta^4\to\infty$ by bounded second moments. No estimate here asserts that (6) is close to necessary, or is satisfied by laboratory fluids.
