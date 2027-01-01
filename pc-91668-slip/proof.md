# Growth at a diffusing slip surface in energy and maximum velocity

Denis Titov · PC-91668

## 1. Statement

In the smooth class of [PC-91668](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91668) use either of the two sizes
$$
 N(t)=\frac{\|w(t)\|_2}{U(\nu t)^{1/4}},\qquad
 M(t)=\frac{\|w(t)\|_\infty}{U}.
$$
The squared $L^2$ norm integrates over the perpendicular coordinate $y$ and averages over the tangential periods. The maximum is an essential supremum of Euclidean length. Use the **same** size at entry and exit. Write $F_N,F_M$ for $U^2/\nu$ times the infimum of terminal times with size at most $\delta$ at some positive earlier time and at least $c_0$ at exit. The periods and entry time are free. Velocity and pressure are periodic along the layer. The perturbation of the unforced error-function shear has bounded energy and time-integrable squared gradient on the closed interval.

**Theorem.** For $d=2,3$ and all sufficiently small fixed $c_0>0$, put $B=\log(c_0/\delta)$. For sufficiently small $\delta$ and an absolute $c>0$,
$$
 \pi B^2+c B^{5/3}\ \le\ F_j(\delta)\ \le\
 36.4\log^2(1/\delta),\qquad j=N,M.                              \tag{1}
$$
Thus the answer to the stated order question for $N$ is yes. Sebastian Drazsky's submission 17811 already gives that order, the lower bound $\pi B^2$ for $N$ and the upper examples for both sizes. **The upper bound here uses that manuscript**, specifically Proposition 7.1 and the interval choice in its proof of Theorem A(ii), including its numerical work for 36.4. I have not independently certified that construction. The lower estimates below are independent of it.

New points are a strictly growing correction to the energy time bound, a maximum-to-maximum lower bound with no control on the initial width or total energy beyond admissibility, and the optimal order of the instantaneous defect in the energy estimate. This treats the supremum interpretation of Drazsky §8(3). A mixed interpretation suggested by Remark 2.3 gives a different answer, detailed in §6. No sharp leading time constant or sharp second term in the optimal time is asserted.

Scale space by $\nu/U$, time by $\nu/U^2$, velocities by $U$ and pressure by $U^2$. Henceforth $U=\nu=1$. Set
$$
 b=\operatorname{erf}(y/\sqrt{4t})e_x,\qquad
 S=\partial_y b_x=S_0 e^{-y^2/(4t)},\qquad S_0=(\pi t)^{-1/2}.
$$
The difference solves
$$
 w_t-\Delta w+\operatorname{div}F+\nabla p=0,\quad
 F=b\otimes w+w\otimes b+w\otimes w,\qquad \operatorname{div}w=0.
$$
Thus the transport is by $b+w$ and the remaining shear term is $S w_y e_x$, where $w_y$ denotes a component. Throughout, $C,c$ denote positive constants which may change and can be taken common to the two dimensions.

## 2. A loss forced by incompressibility

Define the nonnegative density
$$
 D=2|\nabla w|^2+S_0|w|^2+2S w_xw_y .
$$
We prove, on the periodic cylinder without a cutoff and on its full Euclidean lift with one, that for $t\ge1$
$$
 \int \chi^2 D\ \ge\ c t^{-2/3}\int\chi^2 |w|^2
       -C\frac{t^{-1/4}}{R}\int_{B_{2R}}|w|^2 .                   \tag{2}
$$
In the cylinder case $\chi=1$ and the error is omitted. Otherwise $\chi$ is a smooth cutoff equal to one on a ball of radius $R$, zero outside its concentric double, between zero and one, with derivatives of orders one and two bounded by $C/R$ and $C/R^2$.

Write $a=(e_x-e_y)/\sqrt2$, $w=fa+v$, $v\perp a$. The shear quadratic has eigenvalue $S_0-S$ on $a$ and at least $S_0$ on its orthogonal complement. Thus
$$
 \int\chi^2 D\ge c t^{-1/2} J,\qquad
 J=\int\chi^2\left(|v|^2+\min(y^2/t,1)|w|^2+\sqrt t\,|\nabla w|^2\right).
$$
Let $L=t^{5/12}$. Outside $|y|\le L$ the weighted energy is at most $t^{1/6}J$. In the strip test $a\cdot\nabla f=-\operatorname{div}v$ with $2\chi^2 H f$, where $H$ is $y$ clipped at $\pm L$. In detail, integrate $\operatorname{div}(a H\chi^2 f^2)$ and integrate the resulting $\operatorname{div}v$ term by parts. Since $a\cdot\nabla H=-{\bf1}_{|y|<L}/\sqrt2$,
$$
 \int_{|y|<L}\chi^2 f^2
 \le C\int_{|y|<L}\chi^2 |f||v|
    +C L\|\chi v\|_2\|\chi\nabla f\|_2
    +C(L/R)\int_{B_{2R}}|w|^2 .
$$
Absorb half the left side by Young's inequality. The middle term is bounded by $C L t^{-1/4}J=Ct^{1/6}J$. Adding the exterior and transverse energies proves (2) since $L t^{-2/3}=t^{-1/4}$. On the cylinder this calculation follows by cutting off at large $|y|$ and passing to the limit for $H^1$ fields.

**Sharp order at a single time.** Take $k=t^{-1/3}$, any fixed nonzero smooth $\phi$ compactly supported in $(-1,1)$ and
$$
 \psi=k^{-1}\phi(y/L)\sin(k(x+y)),\qquad
 w=(\partial_y\psi,-\partial_x\psi)
$$
with a zero third component in dimension three. Use period $2\pi/k$. For $I_j=\int|\phi^{(j)}|^2$, direct averaging gives
$$
 \frac{\|w\|_2^2}{L}=I_0+\frac{I_1}{2k^2L^2},\quad
 \frac{\|v\|_2^2}{L}=\frac{I_1}{4k^2L^2},\quad
 \frac{\|\nabla w\|_2^2}{L}=2k^2 I_0+\frac{4I_1}{L^2}
                                   +\frac{I_2}{2k^2 L^4}.
$$
The shear part of $D$ is at most $S_0(L^2|w|^2/(4t)+2|v|^2)$ there. Hence $\int D/\|w\|_2^2\le C_\phi t^{-2/3}$. This and (2) identify the order of the infimum over periods and nonzero solenoidal fields. One may start a smooth solution with these data at the specified positive time. The argument does not assume one evolving disturbance follows these optimizing scales. The accompanying rational check uses the $C^2$ test envelope $(1-u^2)_+^3$ for the identities only.

## 3. Pressure and the energy identity in the stated class

Work first on any fixed positive-time interval $[s,T]$ of admissibility. Constants here needed only for integrability may depend on the cylinder. We give details to avoid assuming uniform decay of smooth solutions at infinity or continuity of their supremum in time.

On the cylinder $w$ belongs to $L^3$ in space-time by $L^\infty_t L^2\cap L^2_t H^1$ and Sobolev interpolation in dimensions two and three. Hence $F\in L^2+L^{3/2}$ in space-time. Modulo a function of time the pressure is
$$
 p=\sum_{ij}\partial_i\partial_j(-\Delta)^{-1}F_{ij}.             \tag{3}
$$
Here is a justification of the functional setting and of the choice of harmonic part.

* The operators with kernels $\int_\eta^A\partial_i\partial_j G_u\,du$, $0<\eta<A<\infty$, for the Euclidean heat kernel $G_u$, have uniform $L^p$ bounds for $1<p<\infty$ by the classical double Riesz transform bound applied to a difference of heat operators. They have integrable kernels. The same bounds hold for periodization along the layer. Indeed for a kernel cut off at fixed distance, truncate the input lift to a large box of entire tangential cells with a buffer of that distance, keep the output on the unbuffered box and divide by the number of cells in the norm to the appropriate power. The buffer fraction tends to zero. Kernel truncation costs at most its $L^1$ tail on both spaces by Young's inequality. The limits $\eta\downarrow0,A\uparrow\infty$ give the Fourier multiplier by $L^2$ convergence and yield the other bounds by density (or interpolation with a nearby exponent).
* Taking the divergence shows the gradient of the difference between the given and constructed pressure is harmonic. After a compact time test it is a sum of spatial derivatives of finite order of $L^2$ and $L^{3/2}$ fields, by the equation itself. Thus it is tempered in space. The Fourier transform in $y$ and series in the periodic variables show only a zero tangential mode polynomial in $y$ can remain. Pairings against translates of any compact spatial test tend to zero at infinity for such sums of derivatives of integrable-power fields. This excludes every nonzero polynomial. This argument uses periodic pressure, including the absence of an imposed tangential gradient.

Testing locally with $w$ gives, with $\rho$ a compact spatial weight,
$$
 \frac{d}{dt}\int\rho|w|^2
 =\int\rho(S_0|w|^2-D)+\int\Delta\rho\,|w|^2+
   \int\nabla\rho\cdot\big((b+w)|w|^2+2pw\big).                  \tag{4}
$$
On the cylinder one can let $\rho$ tend to one using large vertical cutoffs. All fluxes are space-time integrable by (3), $w\in L^2\cap L^3$ in space-time and bounded $b$. A spatial constant in the pressure drops out by incompressibility. Smoothness on compact sets gives the identity between any two endpoints by cutoff and passage to the limit. Thus $\|w\|_2^2$ is absolutely continuous. Weak continuity by local smoothness and the uniform energy bound now gives strong $L^2$ continuity.

Choose an absolute $\kappa>0$ small enough for
$$
 A(t)=\sqrt{t/\pi}-\kappa(t^{1/3}-1)_+
$$
to be increasing and for $S_0-2A'\le c t^{-2/3}$ in (2) at $t>1$. At $t<1$ use $D\ge0$. Equations (2) and (4) imply
$$
 \|w(t)\|_2\le e^{A(t)-A(s)}\|w(s)\|_2,\qquad
 N(t)\le e^{A(t)-A(s)}N(s).                                    \tag{5}
$$

## 4. Uniform local control of energy on bounded portions of the flow

Fix $R=1+T$ and use the lift, a fixed cutoff as in (2) translated to each center $\xi$, and
$$
 E_\xi(t)=\int\chi_\xi^2|w(t)|^2,\qquad E_*(t)=\sup_\xi E_\xi(t).
$$
On any interval where $M\le2$, $E_*$ is finite, measurable by taking rational centers, and $|F|\le C|w|$. At almost every such time one has
$$
 \inf_{\gamma\in\mathbb R}\|p-\gamma\|_{L^2(B_{2R}(\xi))}
       \le C E_*^{1/2}.                                          \tag{6}
$$
All constants are independent of the periods. To see this, first use the finite heat integrals from §3 on the lift, which do give the corresponding periodized convolution by absolute integrability of their kernels. For the part of $F$ in $B_{4R}(\xi)$ use the Euclidean $L^2$ bound and cover by a dimension-dependent number of radius $R$ balls. For the rest subtract the resulting value at $\xi$. The derivative of each kernel is at most $C|x|^{-d-1}$, by integrating the absolute third heat derivative over all positive times. On an annulus of radius $r=2^jR$, $j\ge2$, the absolute integral of $F$ is at most $C(r/R)^d R^{d/2}E_*^{1/2}$ by the ball covering. Thus the oscillation contribution is at most $C(R/r)R^{-d/2}E_*^{1/2}$ pointwise. Sum and take the local norm. Since $F$ at these times is in cylinder $L^2$, the heat integrals converge there in $L^2$, hence locally on the lift. Distance to constants passes to the limit. This proves (6). The local subtraction is related to the pressure expansions of Bradshaw and Tsai, with the lifted estimate supplied here for arbitrary periods.

Using (4) with $\rho=\chi_\xi^2$, subtract the constant in (6) in the flux. Diffusion costs at most $C R^{-2}E_*$ and both transport and pressure at most $C R^{-1}E_*$. In (2) the error for $t\ge1$ costs at most $C R^{-1}E_*$ as well. Therefore
$$
 E_\xi'\le 2A'E_\xi+C R^{-1} E_* .
$$
If $M(s)\le\delta$ and $M\le2$ on the portion from $s$ through $t$, integrate with factor $e^{-2A}$ before taking the supremum. Gronwall and $(t-s)/R\le1$ yield
$$
 E_*^{1/2}(t)\le C R^{d/2}\delta\,e^{A(t)-A(s)}.                \tag{7}
$$
No global energy factor occurs in this estimate.

## 5. Passing to the supremum without a first-hit regularity assumption

The heat operator followed by projected divergence has kernel bounded in $L^1$ by $C u^{-1/2}$ at lag $u$. Indeed the Euclidean expression is a first derivative of the heat kernel plus terms integrating third derivatives from $u$ to infinity, and periodization preserves this bound. Write $\mathbb P$ for solenoidal projection.

We spell out the short-interval argument. For starting time $s_1$ with $M(s_1)\le c_0\le1$, on a length at most an absolute $h>0$ the integral equation
$$
 v(t)=e^{(t-s_1)\Delta}w(s_1)
     -\int_{s_1}^t e^{(t-r)\Delta}\mathbb P\operatorname{div}
        (b\otimes v+v\otimes b+v\otimes v)(r)\,dr                \tag{8}
$$
has a solution bounded in supremum by $2c_0$ and in cylinder $L^2$ by $2\|w(s_1)\|_2$. Picard iteration preserves these balls and contracts for small $h$ since the integral costs $C\sqrt h$ in either norm times the corresponding norm, and the same estimate holds for differences there. The solution is continuous in $L^2$ by the integrable convolution estimate. Its gradient is square integrable in time and space by the linear energy estimate with tensor forcing in $L^2$. It is smooth away from the starting slice. For example, differentiating the tensor in the iteration, the norm of one derivative weighted by $\sqrt{t-s_1}$ is bounded by the differentiated heat data plus a bounded source from derivatives of $b$ and a term with coefficient $C\sqrt h$ by the beta integral. Here $s_1>0$ and derivatives of $b$ need not be uniform as $s_1\to0$. Shortening intervals and restarting inside gives successive derivatives, also in $L^2$, and the equation gives time regularity.

The given smooth finite-energy solution agrees with this one. For the difference $z=w-v$ the transport by $b+w$ cancels in energy, leaving a term from $z\cdot\nabla(b+v)$. Integrate by parts to bound it by $\|b+v\|_\infty\|z\|_2\|\nabla z\|_2$. The cutoff proof of (4) applies to the difference on each interval away from $s_1$, since the pressure difference has the same integrability and the new fluxes are integrable there. Let the lower endpoint decrease to $s_1$ by strong $L^2$ continuity, absorb half the dissipation and apply Gronwall. Thus (8) holds for $w$ including the pointwise time bounds by local smoothness. This use of uniqueness is confined to a bounded comparison interval.

Start with $\delta<c_0$. Concatenate steps of length $h$ up to $T$, shortening the last, as long as endpoint sizes stay at most $c_0$. On any such constructed portion including the latest step, $M\le2$. Let $Y$ be the supremum of $M$ on it. For every time $t$ there use (8) from $\max(s,t-h)$, valid across step boundaries by the semigroup law. The integral costs at most $C\sqrt h\,Y\le Y/2$ on reducing $h$ once. For $t-s<h$ the heat data cost at most $\delta$. For lag $h$ they cost $C_h E_*^{1/2}(t-h)$ by summing the Gaussian on unit balls of the lift and applying Cauchy–Schwarz. Since $R\ge1$, (7) gives
$$
 Y\le C\delta(1+T)^{d/2}e^{A(T)-A(s)}.                          \tag{9}
$$
If this last bound is strictly less than $c_0$, every step including the last is justified and the target cannot be attained. This avoids presuming that the supremum of a smooth finite-energy field on an unbounded cylinder varies continuously.

## 6. Terminal times and the two readings of the maximum condition

For either successful same-size test (5) or (9) gives
$$
 B\le \sqrt{T/\pi}-\kappa(T^{1/3}-1)_+ + C\log(2+T).
$$
Hence $T$ tends to infinity as $B\to\infty$, and eventually
$\sqrt{T/\pi}\ge B+(\kappa/2)T^{1/3}$. First use $T\ge\pi B^2$ on the right, then square. This gives the lower side of (1) uniformly before taking the infimum.

For the upper side, Drazsky Proposition 7.1 with the fixed interval chosen in Theorem A(ii) supplies smooth planar differences having both entry sizes at most $C_I\epsilon$ and both terminal sizes at least $c_I>0$ by time $c_I'\log^2(1/\epsilon)$, with $c_I'<36.4$. Taking $\epsilon=\delta/C_I$ and $c_0\le\min(1,c_I)$ yields (1) for sufficiently small $\delta$. Extend constantly in the third coordinate for dimension three. Only a finite constant in that proposition is needed for the order result. Restoring dimensions multiplies the time bounds by $\nu/U^2$.

Finally suppose only $M(s)\le\delta$ is required at entry and only $N(T)\ge c_0$ at exit. With no width or initial energy cap the infimum is zero. For arbitrary $0<s<T$ take an additional horizontal heat shear with initial profile $\delta\phi(y/L)e_x$, where $\phi$ is smooth, compactly supported, nonzero and bounded by one. Advection vanishes identically. The terminal energy norm is $\delta\sqrt L\,\|e^{(T-s)\partial_{yy}/L^2}\phi\|_2$, which diverges with $L$ by strong continuity, although every fixed $L$ gives an admissible flow. This mixed test allows large initial relative energy and is distinct from the stated problem.

## References

- [PC-91668, statement and admissible differences](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91668).
- Sebastian Drazsky, [proposal 17723](https://github.com/OpenRSI-Foundation/physics-commons/issues/17723), [submission 17811](https://github.com/OpenRSI-Foundation/physics-commons/issues/17811) and [pinned manuscript, especially Remark 2.3, Proposition 7.1 and §8(3)](https://github.com/sebastiandrazsky/einstein-fluids/blob/e35b55ecab367bf6cb851b2f3b6d4bce0209b396/papers/10-growth-at-small-viscosity/10-growth-at-small-viscosity.pdf).
- Zachary Bradshaw and Tai-Peng Tsai, [On the local pressure expansion for the Navier–Stokes equations](https://arxiv.org/abs/2001.11526), background on local pressure representations.
