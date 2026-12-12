# Smooth driving pulses and a change of the low-cutoff law

PC‑1640 · Extension of [the two-field result](coupled.md). The frequency comparison is in [profile.md](profile.md).

## 1. A temporal filter changes the transfer

Keep the two nonzero horizontal drives, the guide field, viscosities and notation of the coupled result. For each sign $s$, replace the vertical white forcing in the envelope by a stationary smooth process
$$
 \sigma_s \int_{t-D}^{t} K_s(t-u)\,dW_s(u),\qquad
 K_s\in C^\infty_c((0,D)), \quad K_s\ne0.
$$
The equation now uses this quantity times $dt$. Take independent circular noises as before. The spatial wave number stays one. The pulse duration, time law and all parameters in the force are fixed across viscosities. Differentiating the convolution kernel gives versions with smooth paths, e.g. by integration by parts against a continuous Brownian path on each finite time interval. Complex kernels are allowed since the physical field uses a real part. Real kernels suffice for both examples below.

Use $A=A_{-s}(0)=F_{-s}/(2b)$ for the limiting advecting amplitude and let $\psi_{s,0}$ be the limit of the mean-zero phase function from §3 of the coupled paper, using the corresponding sign $s$. Set
$$
 q_{s,n}=\left|\frac{1}{2\pi}\int_0^{2\pi}
  e^{-i\psi_{s,0}(z)}e^{-inz}\,dz\right|^2,\qquad
 \widehat K_s(\omega)=\int_0^D K_s(h)e^{i\omega h}\,dh.
$$
The nonnegative $q_{s,n}$ sum to one. Define
$$
 W_s^*(y)=\sum_{n\in\mathbb Z}q_{s,n}
     |\widehat K_s(A\sin y-2sb n)|^2,\qquad
 H_s^K(x)=\left\langle W_s^*(y)\exp\left(-\frac{2x^3}{3|\cos y|}\right)\right\rangle_y .
                                                               \tag{18}
$$
The brackets denote normalized angular integration. The weights are smooth since derivatives of the transform are bounded on the real line. At $x=0$ take the a.e. limiting integrand. Write $I_s=\sigma_s^2/8$ as before. Now **actual input depends on the pulse**.

For either direction and every cutoff $K\ge1$, the nonlinear flux is
$$
 \Pi_i(K)=\sum_s I_s H_s^K(K/(d_i\ell_s))
         +O\left(\sum_s I_s\ell_s^{-1/3}\right),                \tag{19}
$$
uniformly in the cutoff, with constants depending on the fixed smooth kernels and parameters. The vertical input tends to $\sum_s I_s\langle W_s^*\rangle$. The joint spectral test formula (17) holds with the measure for sign $s$ multiplied by $W_s^*(y)$ in (5). In the sector density one similarly replaces $h_*$ by $-(H_s^K)'$ in the corresponding summand. The superscript $K$ in $H_s^K$ refers to the kernel, independently of the numeric cutoff.

## 2. Reduction to a smooth initial amplitude

A unit noise increment in sign $s$ at $t_0$ generates a deterministic response at age $t$,
$$
 v(t)=\int_0^{\min(t,D)} K_s(h)\mathcal U_\nu(t_0+t,t_0+h)e_s\,dh ,
$$
with $e_s$ the constant unit profile in component $s$ and $\mathcal U_\nu$ the unforced vertical evolution. Stochastic Fubini is justified by compact pulse support and the exponential contraction at fixed viscosity. The same Itô isometry as in (12) now uses $v(t)$. The noise increments are orthogonal even when the pulses overlap in time. All spatial forcing remains inside a cutoff $K\ge1$, so the stationary flux identity as external dissipation still holds. It is not necessary that the rate of injection be a white-noise Itô correction.

During $0\le t\le D$, the $H^2$ norms of $v$ are bounded uniformly in viscosity and phases. Differentiate (10) in space up to twice, use skew translation, nonpositive diffusion and bounded first and second derivatives of $U_\pm$, then integrate the differential inequality. Thus this portion costs $O(\nu)$ in integrated dissipation. At age $D$ the solution differs by $O(\nu)$ in $L^2$ from the zero-viscosity pulse response, using the same horizontal initialization formula at $\nu=0$. Indeed all coefficient differences are $O(\nu)$ and this smooth comparison profile has bounded second derivatives. Use contraction applied to the difference equation.

Along the receiving characteristic $y(t_0+h)=y(t_0)-sb h$ put $y_*=Y_s+\delta_{-s}(0)$ and $\zeta=Y_{-s}(t_0,y(t_0))$. The other phase on this characteristic equals $\zeta-2sb h$. In the zero-viscosity pulse response only the receiving component is occupied. Its value at age $D$ is
$$
 B_s=\exp[-iDA\sin y_*+i\psi_{s,0}(\zeta-2sbD)]
  \int_0^D K_s(h)e^{ih A\sin y_*}
             e^{-i\psi_{s,0}(\zeta-2sb h)}\,dh .                \tag{20}
$$
This follows by integrating $-iU_{-s}$ along each characteristic from the time of each part of the pulse. The incoming independent uniform phases make $\zeta$ uniform even conditional on $y_*$ at a fixed spatial point and time. Thus averaging $|B_s|^2$ in $\zeta$ gives (18) by Fourier orthogonality. The amplitude and its first three spatial derivatives are bounded, uniformly in the starting time.

For ages after $D$ restart §3 of the coupled paper at $t_0+D$. Multiply $w^0$ by $B_s$ transported by $D_s$, and use (13) on that product. The opposite corrector now has a starting norm $O(\nu)$, which adds only $O(\nu)$ to the error in (15). Each new spatial derivative term puts a bounded derivative on $B_s$, and there is no additional $D_s$ term. Hence the estimates (14)–(16) and the window comparison hold with constants depending on the pulse. The leading measure is multiplied by $|B_s|^2$. In this formula the finite-viscosity sine phase differs from $y_*$ by a constant $O(\nu)$. Change the integration angle so that the cosine in (16) is exact. Only the smooth weight is then shifted, by $O(\nu)$ in uniform norm. Conditional phase averaging gives (19). The dissipation of the post-pulse tail equals the squared norm at $D$ by (11), giving the limit of the total input. The same argument with the identity matrix in the dissipative norm as in (17) gives the energy statement.

## 3. Two physically different families of drive

Take one sign and write $W=W_s^*$. If $W$ is positive at either critical phase, then
$$
 H_s^K(0)-H_s^K(x)
 \sim \frac{2}{3\pi}\big(W(\pi/2)+W(3\pi/2)\big)
       x^3\log(1/x^3)\qquad(x\downarrow0).                      \tag{21}
$$
Indeed set $a=2x^3/3$. Each side of each simple cosine zero contributes the value of $W$ there times $a\log(1/a)/(2\pi)$ up to $O(a)$. This follows by splitting at $|\cos y|=a$ and bounding the integrated quadratic remainder away from the zero as in the scalar paper. A positive bump of sufficiently short support has nonzero transform at any prescribed finite frequency. Choose one $n$ with $q_{s,n}>0$ and a short enough bump to obtain positivity at both phases.

Here is a pulse with a different leading law for the very same shear parameters. Put $\Delta=\pi/b$ and choose a real nonzero smooth bump $\varphi$ with compact positive-time support. Take $D$ large enough for three translates and put
$$
 K_s(h)=\varphi(h)-2\cos(\Delta A)\varphi(h-\Delta)+\varphi(h-2\Delta).
$$
The transform becomes $2e^{i\Delta\omega}[\cos(\Delta\omega)-\cos(\Delta A)]\widehat\varphi(\omega)$. It vanishes at both $\pm A$ and all their shifts by $2sb n$. Thus $W(y)=O(|\cos y|^4)$ near the two critical phases by the mean value bound and $1-|\sin y|\le\cos^2 y$. Also $W$ is not identically zero. At any index of positive weight the transform cannot vanish on a whole interval since it is entire and the kernel is nonzero. Now dominated convergence gives
$$
 H_s^K(0)-H_s^K(x)
 \sim \tfrac23 x^3\left\langle W(y)/|\cos y|\right\rangle_y .    \tag{22}
$$
One can use this pulse for both signs with their respective $A$, and rescale the drives by constants so the two cases have the same **limiting** input. This removes the logarithmic factor in both directional profiles without changing the spatial support of the force. These are successive limits, viscosity first, then $x\downarrow0$. Formula (19) alone need not resolve a correction smaller than its absolute error at positive viscosity. This observation concerns the constructed stationary family, with the same absence of nonlinear feedback onto the horizontal shear as before.
