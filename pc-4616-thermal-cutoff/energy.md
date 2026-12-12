# A macroscopic energy inequality despite divergent Itô input

Denis Titov · 12 December 2026 · Part II of [PC‑4616](README.md)

## 1. Model and scale bookkeeping

Take the Fourier Galerkin interpretation of the Landau–Lifshitz equation, as in [Eyink and Peng, equations (5)–(9)](https://arxiv.org/pdf/2409.13103). Work on the fixed $2\pi$ cube with normalized volume in the mean-zero real solenoidal subspace at $0<|k|_\infty\le\Lambda$. A spherical cutoff also works. Use the orthogonal projected nonlinearity, without aliasing. Take the projection of a single deterministic $L^2$ initial field and a common continuous deterministic low-mode force. The model is the full velocity cutoff, with fluctuation and viscosity acting on the same retained degrees of freedom.

Put $R=\mathrm{Re}$, $\nu=1/R$, $\Lambda\asymp R^\chi$, $3/4<\chi<1$. In real orthonormal coordinates the equation has exactly [form (1)](kernels.md) with
$$
 D=\nu(-\Delta),\qquad B(u)=-\Pi_\Lambda\mathbb P(u\cdot\nabla u),
 \qquad \theta=c_T R^{-11/4},\quad c_T>0 .
$$
Indeed the projected divergence of the Gaussian stress has covariance $2\theta\nu |k|^2$ per transverse real coordinate, with $2\theta\nu$ proportional to $R^{-15/4}$. In contracting the isotropic symmetric stress tensor with two copies of $k$, the longitudinal $k\otimes k$ term drops out under the Leray projector. The convention for volume and the fixed thermal ratio are absorbed in $c_T$. The number $n$ of real coordinates is twice the number of retained nonzero wavevectors counting both signs in three dimensions. Tangency $u\cdot B(u)=0$ in the phase space follows by integration by parts. For phase-space divergence, differentiate the quadratic term in each orthonormal real sine or cosine basis direction $e$. The terms $\langle e,(u\cdot\nabla)e\rangle$ vanish by incompressibility and $\langle e,(e\cdot\nabla)u\rangle=0$ since $(e\cdot\nabla)e=0$. Thus the drift meets both requirements of Part I.

Write $E_t=\|u_t\|_2^2/2$, $d_*=\|D\|_{\rm op}$, $d_\Sigma=\operatorname{tr} D$, $h=1/d_*$. We have
$$
 n\asymp\Lambda^3,\quad d_*\asymp\nu\Lambda^2,\quad
 d_\Sigma\asymp n d_*,\quad (\det D)^{1/n}\ge c_0 d_* .
$$
For the last bound the fraction of coordinates with $D_i/d_*\le x$ is at most $C x^{3/2}$ on $(0,1)$ by counting lattice points, including the fact that the count vanishes below the first eigenvalue. Integrating this bound at $x=e^{-s}$ over $s\ge0$ controls the mean of $\log(d_*/D_i)$ by an absolute constant.

Two different sizes matter. Write
$$
 b_R=n\theta\asymp R^{3\chi-11/4},\qquad
 J_R=\theta d_\Sigma\asymp R^{5\chi-15/4}.                         \tag{6}
$$
At equilibrium with no external forcing the Gaussian density proportional to $e^{-E/\theta}$ is invariant by direct substitution. Its mean energy is $b_R/2$. No equilibrium start is used below. $J_R$ is the Itô power, which **diverges on the entire path**. Use of the prescribed Taylor scaling to set the stress amplitude should therefore be distinguished from imposing a finite raw viscous loss of the entire cutoff field.

## 2. Pathwise-in-time estimates in probability

Take $T>0$ fixed. Constants can depend on $T$, the initial energy bound, the integrated force norm and on a fixed moment index $1\le p<\infty$. They are uniform in large $R$. Set
$$
 G_T=\sup_{0\le s\le t\le T}(E_t-E_s-W^f_{st}),\qquad
 E_*=\sup_{t\le T} E_t,\qquad W^f_{st}=\int_s^t\langle u_r,f_r\rangle\,dr.
$$

**Theorem.** For the entire range of $\chi$,
$$
 \|E_*\|_{L^p(\Pr)}\le C_p(1+b_R),\qquad
 \left\|\sup_{s\le t\le T}
 \left|\nu\int_s^t\|\nabla u_r\|_2^2dr-J_R(t-s)\right|\right\|_p
 \le C_p(1+b_R).                                                \tag{7}
$$
When $3/4<\chi<11/12$ one also has
$$
 \|G_T\|_p\le C_p b_R(1+|\log b_R|)=o(1).                       \tag{8}
$$
In (7) the second supremum is over all subintervals of $[0,T]$. In particular for each fixed positive duration the ratio of raw integrated loss to thermal input tends to 1 in every fixed finite $L^p$, since $(1+b_R)/J_R\to0$. Bound (8) controls the **sign** of the remaining macroscopic balance.

**Proof.** The energy identity for each cutoff is
$$
 E_t-E_s-W^f_{st}=J_R(t-s)-\int_s^t x_r^TDx_r\,dr+M_t-M_s ,
 \quad [M]_T=2\theta\int_0^T x_r^TDx_r\,dr\le4\theta d_* T E_* .
                                                               \tag{9}
$$
Here $x$ is the vector of velocity coordinates. All fixed moments exist at fixed cutoff by stopping (9), bounding the force by $\sqrt{2E_*}\int\|f\|$ and using a martingale maximal inequality before removing the stop. In detail the required inequality is $\|\sup|M|\|_p\le C_p\|[M]_T^{1/2}\|_p$ for even integers $p\ge2$. Apply Doob in $L^p$ and Itô to $M^p$ to bound the $p$th maximal moment by $C_p\mathbb E[\sup |M|^{p-2}[M]_T]$, then use Hölder. Larger even indices imply the claimed conclusions for all smaller $p$.

Consider a grid $0,h,2h,\ldots,\lfloor T/h\rfloor h$ and put
$$
 Y_\delta=\max_{i<j}[(1-\delta)E_{jh}-E_{ih}-W^f_{ih,jh}]_+
$$
with the empty maximum set to zero. By [the weighted kernel bound (5)](kernels.md), a union bound over pairs and integrating the exponential tail beyond the point where the bound is one,
$$
 \|Y_\delta\|_p\le C_p\big[b_R(1+|\log\delta|)+
                   \theta\log(2+Td_*)\big].
$$
For arbitrary times use the next grid point after $s$ and the last one before $t$. On the two uncovered pieces simply discard loss in (9). If there are fewer than two grid points in the interval its length is at most $2h$. Since $J_R h\le b_R$ both cases give
$$
 G_T\le \delta E_*+Y_\delta+2b_R+4\sup_{r\le T}|M_r|.              \tag{10}
$$
On the other hand $E_*\le E_0+\sqrt{2E_*}\int_0^T\|f_r\|_2dr+G_T$. First take $\delta=1/4$ and bound the work by $E_*/4+2(\int\|f\|)^2$. Taking $L^p$ norms, the martingale term costs at most $C_p\sqrt{\theta d_*}\|E_*\|_p^{1/2}$. Absorb a quarter of $\|E_*\|_p$ by Young's inequality. As $\theta d_*\to0$ and $\log(2+Td_*)=O(n)$, the first inequality in (7) follows. Substitute it in (9) to obtain the second. For $b_R\to0$, repeat (10) with $\delta=b_R$. Here $\sqrt{\theta d_*}=O(b_R)$ since the exponent of $R$ in their ratio is $7/8-2\chi<0$. This proves (8).

Consequently the total excess viscous loss $\int_s^t(\nu\|\nabla u\|_2^2-J_R)dr$ cannot be appreciably negative on any interval in the subcritical range, up to an error going to zero in probability. Indeed its negative part is bounded by $G_T+2\sup|M|$. A bound on its positive part tending to zero is neither used nor obtained.

## 3. Scope of the Taylor assumption

If one imposes an $O(1)$ bound on the expected **unsubtracted** viscous loss integrated over a fixed positive macroscopic interval, that assumption is incompatible with (7) for these cutoff equations. With Taylor scaling for the large-eddy cascade or a net loss after thermal subtraction, this contradiction does not apply. The estimates do not establish a positive turbulent anomaly. The distinction also prevents identifying an equilibrium population of small modes with a positive variance at a resolved scale. See [Part III](limits.md) for compactness and the sign of the global energy inequality, and [Part IV](variance.md) for a test of randomness.
