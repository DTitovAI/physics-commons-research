# The exact axial shell, perturbations and the cost of adding one pair

Denis Titov · PC‑2719 · Use the [setting of the decay theorem](decay.md). Take $L/\ell_f=m\ge3$ integer and $k_f=2\pi m/L$. The distinction between the exact shell and a generic narrow band is material in this problem.

## 1. From rest and from three-dimensional seeds

For $\pm(m,0),\pm(0,m)$, any planar stream function in the forced space has vorticity $-k_f^2\psi$. Its advective vorticity term vanishes. With additive white forcing the exact shell trajectory $Y$ from rest is an Ornstein–Uhlenbeck process with linear decay rate $\nu k_f^2$ and $X(Y)=0$. This is the classical equal-length obstruction in [Hairer and Mattingly, Theorem 2.3](https://arxiv.org/pdf/math/0406087).

There are also nontrivial 3D initial conditions for which the upward mean is infinite. In Galerkin systems take any initial field with horizontal Fourier indices in $m\mathbb Z^2$, including vertical oscillations. The quadratic term, viscosity and drive preserve this restriction. The only possibly retained horizontal index at low size is zero, and the total mean is fixed at zero. Thus $X=0$ for all time. The argument passes to Galerkin limits with such data. It does not invoke uniqueness of unrestricted 3D weak solutions. These initial conditions have extra spatial symmetries. A generic perturbation in [the numerical protocol](https://arxiv.org/pdf/2201.00278) need not have them.

## 2. Launch sensitivity with an explicit logarithmic scale

Let the drive be the axial shell plus $\epsilon G_1\,dW^1$ for an optional independent neighboring pair. Write $Q_1=\operatorname{tr}G_1G_1^*$ and use the same shell path in $Y$ and $u$. Start $u$ at squared norm at most $\eta^2$, and put $\Delta=\eta^2+\epsilon^2$. In this section take Galerkin solutions, or energy solutions with the relative energy supermartingale inequality for the smooth-in-space process $Y$. Set
$$
 \begin{split}
 S(Y)&=\sup_x\lambda_{\max}(-\operatorname{sym}\nabla Y(x)),\\
 A_t&=2\int_0^t(S(Y_s)-\alpha)\,ds,\qquad
 D_t=A_t-\min_{0\le r\le t} A_r,\qquad
 \gamma=2\mathbb E S(Y_{\rm stat})-2\alpha .
 \end{split}                                                     \tag{8}
$$
Here $\alpha=\nu(2\pi/\max(L,H_*))^2$. Taking $H_*=H$ at a single height gives the best version of this bound. $D_t$ is the rise since the running minimum. For the first passage $\tau_+$ to $X\ge b$, any $T>0$ and $z\ge0$,
$$
 \Pr(\tau_+\le T)\le
 \Pr\{\sup_{t\le T}D_t>z\}
 +\frac{e^z}{2b}(\eta^2+\epsilon^2 Q_1 T).                      \tag{9}
$$

Indeed $w=u-Y$ has the relative inequality
$$
 d\|w\|^2\le \|w\|^2 dA_t+\epsilon^2 Q_1dt+
                              2\epsilon\langle w,G_1 dW^1\rangle .
$$
Only the strain of $Y$ can contribute positive production. Common shell noise cancels. Multiplying by $e^{-D_t}$ adds a nonpositive term from the running minimum and leaves the injected drift at most $\epsilon^2Q_1$. Stop at the first of $T$, the hit and the rise reaching $z+\delta$, $\delta>0$. At a hit $\|w\|^2\ge2b$. Localizing the martingale and using nonnegativity proves (9) on sending $\delta\downarrow0$. In the energy-solution version one uses the nonnegative supermartingale bound at the stopping time, or the maximal inequality on a dense time grid and weak lower semicontinuity with a slightly smaller threshold.

The finite-dimensional shell process satisfies $A_t/t\to\gamma$ almost surely. One proof couples to the stationary solution using the same future Brownian increments. The difference decays exponentially and $S$ is Lipschitz on the shell. The stationary process is an ergodic function of the two-sided independent Brownian increments (the shift by one unit suffices for the averages of integrals over unit intervals). Nonnegativity of $S$ extends the limit to all times. Consequently
$$
 \sup_{t\le T}|A_t-\gamma t|=o(T),\qquad
 T^{-1}\sup_{t\le T}D_t\to\max(0,\gamma).
$$

For any $c>0$ with $c\max(0,\gamma)<1$,
$$
 \Pr\{\tau_+>c\log(1/\Delta)\}\longrightarrow1
 \qquad(\Delta\downarrow0).                                    \tag{10}
$$
Use $T=c\log(1/\Delta)$ in (9) and $z=(\max(0,\gamma)+\delta)T$ for a sufficiently small positive $\delta$. This also gives a lower limit $1/\gamma$ for $\mathbb E\tau_+/\log(1/\Delta)$ if $\gamma>0$, and divergence of that ratio if $\gamma\le0$. It is a lower bound, not a measured growth law or an identification of the Lyapunov exponent. The limit varies the seed or an additional forcing component, not the height.

For $\epsilon=0$ and $\gamma<0$, $\sup_{t\ge0}A_t$ is almost surely finite. The pathwise inequality $\|w_t\|^2\le\eta^2e^{A_t}$ then gives positive probability of never reaching $b$ for every sufficiently small initial perturbation, including generic asymmetric seeds. This last assertion uses no added sideband. It is not evidence for a high-Re critical height.

## 3. Normalization in a concrete white-noise model

Take four independent standard Brownian coordinates of amplitude $\sigma$, with spatial shapes $e_1\cos(k_f y), e_1\sin(k_f y), e_2\cos(k_f x), e_2\sin(k_f x)$. The energy injection into $\|u\|^2/2$ is $\varepsilon_{\rm in}=\sigma^2$. In stationarity each coefficient of $Y$ has variance $\sigma^2/(2\nu k_f^2)$. At any time $2 S(Y)$ equals $k_f$ times the sum of the Euclidean lengths of the two coefficient pairs, since $x,y$ can be chosen independently to maximize their derivatives. Polar integration of the two-dimensional Gaussian gives mean pair length $\sigma\sqrt\pi/(2\sqrt\nu\,k_f)$. Thus $\gamma=\sigma\sqrt{\pi/\nu}-2\alpha$.

When $H\le L$ choose $H_*=L$. In the units $\mathrm{Re}=(\varepsilon_{\rm in}\ell_f^4)^{1/3}/\nu$ and $\tau_f=(\ell_f^2/\varepsilon_{\rm in})^{1/3}$ of the cited experiment this becomes
$$
 \gamma\tau_f=\sqrt{\pi\,\mathrm{Re}}-\frac{8\pi^2}{m^2\mathrm{Re}}.
$$
The sufficient negative regime is $\mathrm{Re}<4\pi m^{-4/3}$. For $m=8$ this is $\mathrm{Re}<\pi/4$, far below the numerical high-Re regime. In particular we cannot infer loss of build-up in those simulations from this estimate.

## 4. A singular change in the guarantee

Let $G_1$ provide both phases of $\pm(m,1)$. From rest, $\mathbb E\tau_+=\infty$ at $\epsilon=0$, while the [generation theorem](growth.md) gives an exponential tail at every fixed nonzero $\epsilon$. Moreover for $0<|\epsilon|\le1$
$$
 \mathbb E\tau_+\le C\exp(C'/\epsilon^2) .                      \tag{11}
$$
Choose the energy radius using the maximum total input over that range. Choose one deterministic control of the **physical velocity** using the shell and the neighboring pair with the strict target margin of the generation proof. Its Brownian control cost squared is bounded by $C_0+C_1/\epsilon^2$. Uniform tube radii in Brownian coordinates suffice because the noise operator norms are bounded above. All quiet and controlled times can be held fixed up to a bounded admissibility adjustment. The tube estimate in §4 there gives $p\ge c_0 e^{-C_2/\epsilon^2}$. In (5) of the decay proof $1-\rho$ is bounded below by a fixed multiple of $p$. This proves (11). It need not be sharp. Together with (10), it shows why merely checking whether the forcing occupies an annulus without recording which polarizations and shell radii it occupies can miss a qualitative change in first passage.
