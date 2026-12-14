# Lagrangian time increments forced by a critical Euler energy defect

Denis Titov · Independent researcher · AI-assisted mathematical submission draft  
[OpenPhysics Problem 59](https://openrsi.foundation/openrsi-physics/#task-frontier-onsager-endpoint) · Partial result for independent review

## 1. Results and limits

On an open time interval $I$ and the three-torus of volume one, consider unforced incompressible Euler with mean-zero pressure. Let $D$ denote the signed local defect
$$
 \partial_t (|u|^2/2)+\operatorname{div}((|u|^2/2+p)u)=-D.
$$
Use the big spatial Hölder space. Suppose $u\in L^\infty_t C^{1/3}_x$ in the sense of an essential uniform spatial bound. No continuity in this norm, little-Hölder condition, energy inequality, or uniqueness of the flow is imposed. Use the continuous representative in space-time. An incompressible trajectory law $P$ is a probability on absolutely continuous curves $\gamma$ with $\dot\gamma=u(t,\gamma(t))$ a.e. and uniform spatial marginals at all times. Set $V(t,\gamma)=u(t,\gamma(t))$. We work on compact subintervals interior to $I$, with enough room for all time shifts.

**Theorem A (local, one lag).** The defect is a bounded density. Put $M=\operatorname{ess\,sup}_t[u(t)]_{1/3}$. For arbitrary $h_j\downarrow0$ and arbitrary incompressible trajectory laws $P_j$ for the same solution, form the measures
$$
 \int \phi\,d\mu_j = \int \phi(t,\gamma(t))
 \frac{|V(t+h_j,\gamma)-V(t,\gamma)|}{\sqrt{h_j}}\,dt\,dP_j.
$$
Every local weak limit $\mu$ satisfies, with dimensional constants,
$$
 c M^{-9/2}|D|^2\,dx\,dt\ \le\ \mu\ \le\ C M^{3/2}\,dx\,dt .       \tag{1}
$$
For $M=0$ both quantities vanish. Replacing the speed difference by its squared norm and the divisor by $h_j$ gives a lower bound $c M^{-9}|D|^4$. In particular, any subsequence of vanishing normalized increments in local mean on one choice of incompressible paths forces local conservation there. A nonzero defect of either sign forces increments of order $\sqrt h$ in local root mean square at **every** small lag. An energy change implies such a defect.

**Theorem B (finite samples).** Let $O\Subset I\times\mathbb T^3$ be open, with $D|_O\ne0$ as a distribution. Fix $m$ and distinct real offsets $s_1,\ldots,s_m$. There are $c_O>0$ and $h_0>0$ such that, for all $0<h<h_0$, all real scalar weights $b_j$ and all incompressible trajectory laws,
$$
 \int_{(t,\gamma(t))\in O}\left|\sum_{j=1}^m b_j V(t+s_jh,\gamma)\right|^2
       dt\,dP \ \ge\ c_O h \sum_{j=1}^m b_j^2.                         \tag{2}
$$
The constants can be taken uniform over bounded offsets with prescribed positive minimum separation. In particular the least root mean square error in predicting $V(t+h)$ by a scalar linear combination of any fixed number of samples $V(t),V(t-h),\ldots$ is of order $\sqrt h$, including when weights are refitted at each lag. Persistence supplies the matching upper bound. Weights are common across time and paths on the observation region. See [Theorem D](nonlinear.md) for a nonlinear extension with matrix derivatives, and [the continuum version](filters.md) for an entire shrinking window of past data.

**Theorem C (critical fourth moments and vanishing viscosity).** The conclusion (2) also holds on $O$ with $D|_O\ne0$, given an incompressible trajectory law, for distributional Euler solutions satisfying
$$
 \|u\|_{L^4_{t,x}}+\sup_{0<|z|\le1}|z|^{-1/3}\|u(t,x+z)-u(t,x)\|_{L^4_{t,x}}\le A.     \tag{3}
$$
Local bounds in time suffice. There is also a sequence version. Let $u_j$ be smooth unforced incompressible Navier–Stokes solutions, $\nu_j\downarrow0$, with (3) uniform. Suppose for one fixed smooth test $\phi$ supported in $O$
$$
 \liminf_j\left|\int\phi\,\nu_j|\nabla u_j|^2\right|>0.
$$
Then (2) holds for all sufficiently large $j$ and $a\sqrt{\nu_j}\le h<h_0$ for each fixed $a>0$. Constants may depend on $a$. This covers simultaneous small-time and small-viscosity limits down to a fixed multiple of the indicated time scale, in nondimensional variables.

These are implications. Existence of a dissipative solution in the exact Hölder class and the universal conservation alternative both remain undecided by these results.

## 2. Estimates available without strong time continuity

In this section all estimates may be used either with the space-time $L^4$ hypothesis, or in the uniform spatial case with supremum norms. Write $w=\rho_\ell*u$ with a fixed smooth compactly supported probability kernel at spatial length $\ell$, $r=u-w$, $D_t=\partial_t+u\cdot\nabla$ and $B=D_t w$. Pressure is recovered by periodic double Riesz transforms of $u\otimes u$, so $p$ is locally in $L^2$ under (3). On a fixed enlarged interior time interval one has
$$
 \|r\|_4\le C A\ell^{1/3},\qquad
 \|\nabla w\|_4\le C A\ell^{-2/3},\qquad
 \|B\|_2\le C(A^2\ell^{-1/3}+\nu A\ell^{-5/3}).                      \tag{4}
$$
Under the uniform assumption the same three inequalities hold with supremum norms and $M$ in place of $A$. Here $\nu=0$ for Euler.

For completeness, with $C_\ell=(u\otimes u)_\ell-w\otimes w$,
$$
 B= -\nabla p_\ell-\operatorname{div}C_\ell+
          r\cdot\nabla w+\nu\Delta w .
$$
Differentiating the covariance gives integrals against $\nabla\rho_\ell$ of $(u(x-z)-w(x))^{\otimes 2}$. The viscous term uses one increment against $\Delta\rho_\ell$. For the pressure gradient the kernel $\nabla\partial_i\partial_j(-\Delta)^{-1}\rho_\ell$ on the torus is bounded by $C(\ell+\operatorname{dist}(z,0))^{-4}$. Indeed outside twice the support radius this follows by differentiating the periodic Green function, and inside, one convolves the locally integrable Newton potential with three derivatives of the mollifier. The constant and both cross terms integrate to zero by the zero mean of the kernel and incompressibility. Thus one can use the product of two spatial increments. Integrating the kernel bound against $|z|^{2/3}$ costs $C\ell^{-1/3}$. This proves (4).

In the uniform Euler case $w$ has a continuous representative by its equation and converges uniformly to the desired representative of $u$. Incompressible laws exist by taking weak limits of volume-preserving flows of spatial mollifications with uniform initial position. Equibounded speeds give compactness and uniform convergence passes the integral equation to the limit. For (3) we only use a law with the stated properties. The values of $u$ along it are determined up to $dt\,dP$ null sets. At fixed $\ell$, the equation gives $\partial_t w\in L^2_t C^1_x$ on compact intervals, so the derivative of $w(t,\gamma(t))$ is $B(t,\gamma(t))$ by the ordinary chain rule, also obtainable by time smoothing. All Eulerian space-time norms transfer to path norms by the marginals.

Writing $\delta_h V=V(t+h)-V(t)$, (4) and the fundamental theorem along curves give
$$
 \|\delta_h V\|_{L^2(dt\,dP)}
 \le 2\|r\|_2+h\|B\|_2 \le C_A \sqrt h \quad(\nu=0)                  \tag{5}
$$
by $\ell=h^{3/2}$. In the uniform Euler case $\ell=(Mh)^{3/2}$ gives $|\delta_h V|\le C M^{3/2}\sqrt h$ on every trajectory. In the viscous case the first inequality with $\ell=h^{3/2}$ gives $\sup_{0\le s\le h}\|\delta_s V\|_2\le C_{A,a}\sqrt h$ whenever $h\ge a\sqrt\nu$. Constants in local estimates include the duration of the enlarged interval.

## 3. Defect identity and freezing one endpoint

Use $D_\nu=D$ for Euler and $D_\nu=\nu|\nabla u|^2$ for the smooth viscous case. Testing momentum by $\phi w$ and subtracting the transported balance of $|w|^2/2$ gives exactly
$$
 \langle D_\nu,\phi\rangle
 =-\int\phi\, r\cdot B
   +\int\left(\tfrac12 |r|^2 D_t\phi +p r\cdot\nabla\phi\right)
   +\nu\int\nabla u:\nabla(\phi w)
   +\nu\int (|u|^2/2)\Delta\phi.                                   \tag{6}
$$
All pairings are space-time integrals. The Euler test is justified by time smoothing at fixed $\ell$ in the norms above. The middle integrals tend to zero uniformly by (3)–(4). The last term comes from local diffusion of kinetic energy and is $O_\phi(\nu)$ by (3). For the term with $\nabla u$ in the viscous case, the energy identity bounds $\|\sqrt\nu\nabla u\|_2$ locally uniformly. One may start at an earlier time of bounded kinetic energy selected from the uniform $L^4$ integral. The term is $O_\phi(\sqrt\nu(1+\ell^{-2/3}))$. In uniform Euler, $|r\cdot B|\le CM^3$, proving the density assertion.

Write $W,R,B,\Phi$ for $w,r,B,\phi$ on paths. Integrals with respect to $dt\,dP$ extend over a common enlarged interval with cutoff zero near its ends. For $h>0$ small,
$$
 \int\Phi R\cdot B =
 \int\frac{\Phi(t)}h\int_0^h R(t+s)\cdot B(t+s)\,ds\,dt\,dP + O_\phi(h). \tag{7}
$$
Indeed replacing $\Phi(t+s)$ by $\Phi(t)$ costs at most $h\|D_t\phi\|_4\|r\|_4\|B\|_2$, uniformly for the scales below. Freeze $V(t)$ only. Since $W'=B$ along the path,
$$
 \begin{split}
 \int_0^h R(t+s)\cdot B(t+s)\,ds
 &= \tfrac12(|R(t)|^2-|R(t+h)|^2)
    +R(t+h)\cdot\delta_h V-\tfrac12|\delta_h V|^2\\
 &\quad+\int_0^h\delta_s V\cdot B(t+s)\,ds .                           \tag{8}
 \end{split}
$$
This does not differentiate $V$. After pairing with $\Phi(t)/h$, the first term is $O_\phi(\|r\|_4^2)$ by moving the difference onto the test.

In uniform Euler take $\ell=(\lambda\sqrt{Mh})^3$, for each fixed $\lambda\ge1$. Then $\|r\|_\infty\le C\lambda M^{3/2}\sqrt h$ and $\|B\|_\infty\le CM^{3/2}/(\lambda\sqrt h)$. The last integral in (8), divided by $h$, has magnitude at most $CM^3/\lambda$ by (5). The other two terms involving $\delta_h V$ after division are bounded by $C\lambda M^{3/2}|\delta_h V|/\sqrt h$. Passing to a weak limit gives
$$
 |\langle D,\phi\rangle|
 \le C\lambda M^{3/2}\int|\phi|\,d\mu+C M^3\|\phi\|_1/\lambda .
$$
By (5) the limit has bounded density. Localize for a countable dense set of $\lambda\ge1$ and optimize. Where the density $a$ is small and positive take $\lambda=(M^{3/2}/a)^{1/2}$, where $a=0$ let $\lambda$ tend to infinity, and elsewhere use $|D|\le CM^3$. This yields (1). The squared version follows by Cauchy–Schwarz against nonnegative test functions and localization, extracting a common subsequence.

For (3) set $\ell=(\lambda\sqrt h)^3$, $\lambda\ge1$, and take a smooth cutoff $0\le\chi\le1$ supported in $O$ and one on a neighbourhood of $\operatorname{supp}\phi$. Write
$$
 z_h=\|\chi(t,\gamma(t))\delta_h V\|_2/\sqrt h .
$$
The two endpoint products cost $C_\phi(\lambda z_h+z_h^2)$ by (4), with $z_h$ bounded by (5). The integral term costs $C_{\phi,A,a}/\lambda$ since $\sqrt h\|B\|_2\le C(A^2/\lambda+A\nu/(\lambda^5 h^2))$. The two viscous contributions in (6) together cost at most $C_{\phi,A,a}/\lambda^2+o(1)$. Hence
$$
 |\langle D_\nu,\phi\rangle|\le
 C_{\phi,A,a}(\lambda z_h+1/\lambda)+o_{\lambda,\phi}(1).             \tag{9}
$$
Here the error vanishes for fixed $\lambda$ as $h\to0$, uniformly when $\nu\le h^2/a^2$. For a nonzero pairing bounded away from zero, first fix a sufficiently large $\lambda$, then take $h$ sufficiently small. This proves a uniform positive lower bound on $z_h$.
## 4. From one lag to a full family of predictions

Let $Y(t,\gamma)=\chi(t,\gamma(t))V(t,\gamma)$, extended by zero in time. The cutoff error in shifting it is $O(h)$ in $L^2(dt\,dP)$, by the $L^4$ bounds on $D_t\chi$ and $V$. It follows from (5) and (9) that with uniform $d,L>0$,
$$
 d s\le \|Y(t+s)-Y(t)\|_2^2\le Ls \quad
 (a\sqrt\nu\le s\le s_0,\ s>0).                                    \tag{10}
$$
Only the lower bound at $s\ge h$ will be used below. Write $d\sigma(\xi)=\int|\widehat Y(\xi,\gamma)|^2\,dP\,d\xi$ with the unitary time Fourier transform using angular frequency. Thus the middle expression is $\int|e^{is\xi}-1|^2\,d\sigma$.

Choose small $\epsilon>0$ and large $K>1$ depending only on $d,L$. The part at $|\xi|<\epsilon/s$ is at most $4L\epsilon s$ by using the upper estimate at $s/\epsilon$ and $|e^{iz}-1|\ge |z|/2$ for $|z|\le1$. The part at $|\xi|>K/s$ is at most $12Ls/K$ by averaging the upper bound over delays in $[s/K,5s/K]$. Indeed the average of $|e^{ir\xi}-1|^2$ is at least $2-4/4=1$ there, while the average of $Lr$ is $3Ls/K$. Thus if $4L\epsilon+12L/K<d/2$,
$$
 \sigma\{\epsilon/s\le|\xi|\le K/s\}\ge ds/8                           \tag{11}
$$
whenever $s/K\ge a\sqrt\nu$ and $s/\epsilon\le s_0$, with $K\ge5$.

Here is a uniformity argument that avoids estimating zeros of a family of exponential polynomials. Suppose (2) fails along a sequence $h\downarrow0$, with normalized weights $\sum b_j^2=1$. Pass to a subsequence on which weights and offsets converge. Separation ensures distinct limiting offsets. The cutoff error estimate gives
$$
 \int |P_h(h\xi)|^2\,d\sigma(\xi)=o(h),\qquad
 P_h(z)=\sum b_j e^{is_j z}.
$$
This uses the same cutoff at the observation time before commuting it through each of the finitely many shifts. The limit polynomial $P_*$ is nonzero by the Vandermonde determinant for its first $m$ Taylor coefficients. Its zero at zero, if present, is isolated. Fix a finite $N\ge K$ so large that $P_*$ has no zero for $\epsilon/N\le |z|\le K/N$. Then $|P_h|$ has a uniform positive lower bound on that compact set. Apply (11) at $s=Nh$. Its contribution is at least a fixed positive multiple of $Nh$, a contradiction. This proves (2). For the sequence case the contradiction argument uses $j\to\infty$, $h\to0$ with $h\ge a\sqrt{\nu_j}$. This suffices for uniform constants for all sufficiently large $j$ and all sufficiently small admissible lags.

## 5. Position data

The same argument gives a consequence using only positions. Lift each path continuously to Euclidean space on the observation interval. For any fixed finite stencil as in (2) with
$\sum b_j=\sum b_j s_j=0$, the squared integral with $\gamma(t+s_jh)$ in place of $V(t+s_jh)$ is bounded below by $c_O h^3 \sum b_j^2$. To see this, write the normalized combination divided by $h$ as
$$
 \sum b_j\int_0^{s_j} V(t+rh)\,dr .
$$
After inserting $\chi$ its multiplier is $P_h(z)/(iz)$, with a removable singularity, and the cutoff error is still $O(h)$ in $L^2$. The same annulus proves the assertion. The first-moment cancellation and (5) give the matching order for bounded coefficients, using the small-delay bound for all shifts of bounded size relative to $h$. In particular the second difference of positions at times $t-h,t,t+h$ has local root mean square comparable to $h^{3/2}$. The conclusion is independent of the chosen lift.

## 6. Interpretation

The proof gives a necessary time signature of any critical energy defect. A trajectory law may change with the lag. No translation invariance of that law in time or stationarity in distribution was used. The measure in (11) uses the squared ordinary time Fourier transform of windowed data. It is unrelated to assumptions of a stationary inertial range. For a time interval with constant global energy, a local defect may still have both signs. Conversely, a rough time signature alone does not establish an energy defect.

The [supplement](filters.md) treats a continuum of past samples with bounded weights and an exact test of the spatial hypothesis. See [sources and comparisons](sources.md) for connections with existing results.
