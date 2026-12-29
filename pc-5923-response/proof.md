# How much of the input power goes through the self field of a replenished kinetic plasma?

**Partial result for [PC-5923](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5923).** The plasma is driven from outside. The replacement current removes field energy. A high fraction below means a large flow through this sink. It says nothing by itself about heating of the velocity distribution or a turbulent cascade.

## 1. Setting and results

We use the model of [#12349](https://github.com/OpenRSI-Foundation/physics-commons/issues/12349), [equations (2)–(4)](../pc-5923/proof.md). Here is the full specification needed below. Normalize space on a circle of length $L$ by $dx/L$ and denote its integral by brackets. Velocities $v=(u,v_2,v_3)$ have Lebesgue measure, $e=(1,0,0)$, $M$ is the centered Gaussian with covariance $\sigma^2 I$, $\sigma>0$, and $P$ averages over the sphere at fixed speed. For a mass-one law $f$, let $n=\int f\,dv$, $j=\int uf\,dv$. With $r,\omega>0$, $\kappa=\omega^2$, $\lambda=\kappa L$, $\nu\ge0$ and axial gyrofrequency $\Omega$, use

$$
\begin{aligned}
\partial_t f+u\partial_x f+[(E+F)e+\Omega e\times v]\cdot\nabla_v f
 &=\nu(Pf-f)+r(M-f),\\
E_x&=\kappa(n-1),\qquad \langle E\rangle=0,\\
E_t&=-\kappa(j-\langle j\rangle)-rE.
\end{aligned}
\tag{1}
$$

The last equation follows from the preceding two. The symmetry under transverse velocity reversal keeps the transverse current zero. A longitudinal external circuit and a charge reservoir realize this reduction as in §2 of the linked paper. Time is in units of the forcing period. The plasma frequency is $\omega$ and the removal and injection rate is $r$. Only $\nu$ represents elastic angular scattering.

For integer $i$ and $0\le s<1$ take

$$
 F(i+s,x)=A g_d(s)\sin(k_m x+\theta),\quad
 k_m=2\pi m/L,\qquad
 g_d(s)=6(s/d)(1-s/d)\mathbf1_{0<s<d}/d. \tag{2}
$$

In each period draw independent marks, fresh across periods. The phase is uniform on the circle, $m$ has a fixed law on $1,\ldots,m_*$ and $\Pr(d\le z)=(z/h)^\beta$ for $0\le z\le h<1$, $h>0$, $\beta>3$. Set $\ell=2\pi m_*/L$, $A>0$. The impulse is bounded by $A$ per period, regardless of peak height.

Write $K=\langle\int |v|^2f/2\,dv\rangle$, $K_M=3\sigma^2/2$, $z=E/\omega$, $W=\langle z^2\rangle/2$. Use a bar for expectation over stationary histories and uniform phase within the period. The two rates are

$$
 \mathcal P=\overline{\langle jF\rangle},\qquad
 \mathcal Q=2r\overline W=-\overline{\langle jE\rangle},\qquad
 \mathcal P=r(\overline K-K_M)+\mathcal Q. \tag{3}
$$

Indeed $\dot K=\langle j(E+F)\rangle-r(K-K_M)$ and $\dot W=-\langle jE\rangle-2rW$. For observations on $[0,T]$ use $\mathcal P_T,\mathcal Q_T$ for the time averages of $\langle jF\rangle,2rW$. The integrated balances then keep their endpoint terms.

The old sufficient condition (5) forces $r>2\sqrt{10}\,\omega$. The [comparison proof](budget.md) gives $\mathcal Q/\mathcal P<1/21$ under that condition, and at most $1/6401$ at the parameters of its §7. We prove the following without that condition.

1. **A finite drive.** For $A=\sigma=1$, $r=1000$, $\omega=10000$, $\Omega=10^7$, $\nu\in[0,10^{-3}]$, $h=0.9$, $\beta=4$, $m_*=3$ with equal probabilities, $L=600000\pi$, start at $M$. Almost surely

$$
 \liminf_{T\to\infty}\frac{\mathcal Q_T}{\mathcal P_T}>0.97 .
 \tag{4}
$$

The denominator stays bounded away from zero eventually. This time-average assertion requires no assumption of ergodicity or convergence to a stationary state. In these units replacement is rapid compared with the pulse period and ten times slower than the plasma frequency.

2. **Stability for weak drive.** For each fixed $r,\omega,\sigma,L,m_*$ as above and sufficiently small $A>0$, there is a unique bounded complete response in the class described in §3. It attracts every initial density $f_0\le C M$ of the stated mass and symmetry at rate at least $r/2$ in a polynomially weighted quadratic norm. The threshold is uniform over $0<h<1$, $\nu\ge0$ and $\Omega$. We give a linear expansion with a uniform quadratic remainder for the state. No assertion that $A=1$ meets this smallness condition is needed for (4).

3. **Two sharp weak-drive bounds.** Let $q_h=\lim_{A\downarrow0}\mathcal Q/\mathcal P$ and $\rho=\lim_{h\downarrow0}q_h$. Both exist. Then

$$
 0<q_h<\frac{\omega^2}{r^2+\omega^2},\qquad
 0<\rho<\frac{\omega^2}{2(r^2+\omega^2)}. \tag{5}
$$

For $\rho$ the right side is the supremum at fixed $r,\omega,\sigma$, approached at $\nu=0$ as $L\to\infty$. For $q_h$ fix the ratio $r/\omega$, any allowed $h,\beta$ and the spatial parameters. The right side is the supremum as the common frequency scale varies, approached as $r,\omega$ grow in that ratio at fixed $\nu$. The weak-drive limit is taken first in each statement. At fixed $r,\omega$ we give bounds, without claiming the first supremum over wave numbers alone. Both proofs use independent phases and a parallel field.

4. **Exact power split for finite drive and fast response.** In the [age calculation](ages.md), keep $A>0$, $h$ and all wavelengths fixed. Start at $M$. Take long time averages first, then $r,\omega\to\infty$ at a fixed ratio $\alpha=\omega/r>0$ with $\nu$ fixed. The field fraction tends almost surely to $\alpha^2/(1+\alpha^2)$ and the kinetic fraction to $1/(1+\alpha^2)$. Here convergence is in the upper absolute error sense of (A1), even if the individual long-time averages do not settle at fixed parameters.

The order of limits matters. These results do not take $r=0$, prescribe the distribution in closed plasma turbulence, or extend the speed-tail asymptotics of the earlier paper to the whole parameter region.

## 2. A direct nonlinear test at fixed amplitude

### 2.1. Finite-time dynamics and an energy bound

For clarity, the finite-time part of [§3.1 of the original construction](../pc-5923/proof.md) uses no fast-replacement inequality. For a trial field the distribution is an average over particles last injected from $M$, propagated by characteristics with independent uniform velocity rotations at rate $\nu$. Ages have density $re^{-ra}$ up to the initial time, with remaining mass propagated from the initial law. Each prescribed path of rotations preserves phase volume. Gauss's law gives $E$ by convolution of $n$ against $\lambda(1/2-x/L)$ for $0<x<L$, so $\|E\|_\infty\le\lambda/2$. In time $a$ the velocity in a rotating frame changes by at most $(a+2)A+a\lambda/2$. Thus a Gaussian launch has a velocity envelope equal to its central height times
$\exp(-[(|v|-(a+2)A-a\lambda/2)_+]^2/(2\sigma^2))$.
Use a factor $C$ for the initial contribution. Its velocity integral grows at most cubically in age. Integrating against the age weights bounds $n$ and hence $E_x$, uniformly in time. Splitting at an age proportional to $|v|$ gives an exponential velocity envelope.

On a finite time interval use trial fields with these uniform and spatial Lipschitz bounds. Coupling rotations and injections, the maximum path displacement for two trials is bounded by a finite constant times the time integral of the field difference in sup norm, since $\int\|F_x\|_\infty$ is finite. The sawtooth jump contributes at most the density bound times twice the displacement divided by $L$ before the factor $\lambda$. The smooth part contributes at most displacement divided by $L$. Iteration therefore converges by the exponential series and proves uniqueness. Time regularity of moments and the following balances follow by bounded cutoffs and the envelopes.

Start with $M$. Conditional on the fields each cohort with fixed rotations has the entropy of $M$. Concavity gives $S(f)\ge S(M)$, hence $K\ge K_M$ by relative entropy against $M$. In particular $\mathcal P_T\ge\mathcal Q_T$ for every $T$. For $U=\sqrt{2(K+W)}$, Cauchy–Schwarz gives $|\langle jF\rangle|\le U\|F\|_\infty$. Where $U>\sqrt3\,\sigma$,

$$
 \dot U\le\|F\|_\infty-\tfrac r2 (U-\sqrt3\,\sigma).
$$

Every interval of length one costs at most $2A$ in integrated force. Thus for all times

$$
 U\le B:=\sqrt3\,\sigma+2A/(1-e^{-r/2}). \tag{6}
$$

### 2.2. Project before estimating the pressure

Use $\Pi$ for the orthogonal spatial projection on $1\le |m|\le m_*$. Write $J=\Pi j$, $Z=\Pi z$. Integrating (1) against $u$, using $n=1+E_x/\kappa$ and $Pu=0$, gives the **exact** system

$$
 \dot J=-rJ+\omega Z+F-\nu J+R,\quad
 \dot Z=-rZ-\omega J,\quad
 R=\Pi\left[-\partial_x\left(\int u^2 f\,dv-z^2/2\right)
             +Fz_x/\omega\right]. \tag{7}
$$

No Fourier cutoff has been made on the distributions. In each retained coefficient the derivative on the pressure difference costs at most $\ell B^2$ by (6). In the last product integrate by parts. Both the derivative of the Fourier test and the derivative of the sinusoid cost at most $\ell$ times the undifferentiated peak amplitude. Since $\langle |z|\rangle\le B$, Parseval gives

$$
 \|R\|_T\le R_T^*:=\sqrt{2m_*}\,\ell
 (B^2+2\sqrt2 B I_T/\omega),
 \quad I_T=\|F\|_T,\quad D_T=\|\partial_t F\|_T/I_T ,
$$

where the norm uses $dt/T$ and $dx/L$. The factor $\sqrt2$ converts the sinusoidal rms into peak amplitude.

Put $b=\sqrt{r^2+\omega^2}$. Subtract the instantaneous response $(J_*,Z_*)=(r,-\omega)F/b^2$ from (7). The homogeneous propagator has norm at most $e^{-rt}$, including scattering. The two initial values agree at zero. Young's convolution inequality for the derivative of this response, the term $-\nu J_*$ and the exact remainder gives

$$
 \|(J-J_*,Z-Z_*)\|_T\le I_T\delta_T/b,\qquad
 \delta_T=\frac{D_T+\nu r/b+b R_T^*/I_T}{r}. \tag{8}
$$

For integral $T$, $F$ vanishes at both endpoints. Test the second equation of (7) against $F$. Integrating by parts in time and using $\int\langle F\dot F\rangle=0$ gives

$$
 \mathcal P_T=\frac1{\omega T}\int_0^T\langle Z(\dot F-r F)\rangle dt
 \le \|Z\|_T I_T\sqrt{r^2+D_T^2}/\omega .
$$

Since $\mathcal Q_T\ge r\|Z\|_T^2$, whenever the parenthesis is positive we have

$$
 \frac{\mathcal Q_T}{\mathcal P_T}\ \ge\
 \frac{r\omega}{b\sqrt{r^2+D_T^2}}\left(\frac{\omega}{b}-\delta_T\right).
 \tag{9}
$$

In particular no subtraction of nearly equal work terms is required.

### 2.3. Numerical margins with exact inequalities

By integrating the pulse polynomial, $\int g_d^2=6/(5d)$ and $\int(g'_d)^2=12/d^3$. The pulse $g_d$ is continuous and vanishes at both endpoints, so its weak first derivative has no delta functions. The strong law gives

$$
 I_T^2\longrightarrow I^2=3 A^2\mathbb E(d^{-1})/5,\qquad
 D_T^2\longrightarrow D^2=10\mathbb E(d^{-3})/\mathbb E(d^{-1}).
$$

Here $\mathbb E d^{-j}=\beta h^{-j}/(\beta-j)$ for $j<\beta$. For (4), $I^2=8/9$, $D^2=1000/27$, $B<4$, $\ell=10^{-5}$, $b<10050$. Thus in the limit $0.9<I<1$, $D<6.1$, $R_T^*$ tends to a number below $0.000401$, and $\lim\delta_T<0.011$. Also $\omega/b>0.995$ and $\lim r/\sqrt{r^2+D_T^2}>0.9999$. Consequently (9) has limiting lower bound greater than $0.9999(0.995)(0.995-0.011)>0.97$. Equation (8) also gives a strictly positive lower bound on $\liminf\|Z\|_T$. To extend from integer times, the extra integrals of the work and drain over a partial period are bounded by $BA$ and $rB^2$ respectively. These bounds and the positive denominator prove (4). The controls in [check.py](check.py) verify the margins using rationals.

This example uses a long spatial scale and a field response that is fast compared with the pulse variation in mean square. The short-pulse result below uses a different ordering.

## 3. Uniform stability for small integrated forcing

We work with characteristic solutions of (1) having bounded spatial density on compact time intervals. A complete solution is defined for all real times under the same two-sided sequence of marks, is nonnegative and has mass one. All constants in this section can depend on $r,\omega,\sigma,L,m_*$ and the indicated weights. We take $A\le1$. The amplitude threshold is an existence bound. It has no dependence on $h$, the individual marks, $\nu$ or $\Omega$.

### 3.1. A bound before differentiating

Let $D_s$ be the sum of relative entropies in both directions on normalized space and velocity, and put

$$
 Y^2=2D_{\rm KL}(f\Vert M)+2W/\sigma^2 .
$$

Pairing (1) with $\log(f/M)$ and adding the field energy gives

$$
 \tfrac12(Y^2)'=
 \langle jF\rangle/\sigma^2-rD_s(f,M)-\nu D_s(f,Pf)-2rW/\sigma^2 .
$$

Indeed $\log M$ and $\log Pf$ are radial. Phase volume is preserved by the transport and $\langle jE\rangle$ cancels. For a rough start the identity on intervals bounded away from the start follows along volume-preserving characteristics with the source terms integrated in time. A positive fraction of recent launches provides a Gaussian lower envelope there. Together with the upper envelope of §2 it permits the logarithmic chain rule and velocity cutoffs. At the start the transported initial term converges in $L^1$ by approximation by continuous compactly supported densities and continuity of the flow, and the jump and injection contributions have vanishing mass. The common velocity envelope gives convergence of entropy by uniform integrability, using $|s\log s|\le C\sqrt{s}$ on bounded intervals. This suffices to integrate the upper differential inequality from the initial time.

The exponential moment of the standard Gaussian gives $|\langle jF\rangle|\le\sigma\|F\|_\infty Y$ by the entropy inequality applied to $\pm u F$ and optimization of the multiplier. Thus

$$
 Y(t)\le e^{-r(t-s)/2}Y(s)+\frac{2A}{\sigma(1-e^{-r/2})},\qquad
 \|E(t)\|_\infty\le\lambda Y(t)/2. \tag{10}
$$

Use a regularized square root at zero, then Pinsker's inequality and the sawtooth formula. In particular the field is $O(A)$ at all times for a reference launched from $M$. For a complete solution the contribution of an initial law at age $a$ has mass $e^{-ra}$, so its density is exactly the mixture of all finite-age launches in the limit, in $L^1$. Thus the uniform envelope argument of §2 applies to the whole mixture. Its $Y$ is bounded on the line, so (10) holds with no initial term.

### 3.2. Control of a reference gradient in the presence of tails

Let $f_*$ be such a reference, started at $M$ or complete, and write $\langle v\rangle=(1+|v|^2)^{1/2}$ when the argument is a velocity. We claim that, for each fixed $p>0$,

$$
 \mathop{\rm ess\,sup}_{x,v}\langle v\rangle^p
 (|f_*-M|+|\nabla_v(f_*-M)|+|\partial_x f_*|)\le C_p A . \tag{11}
$$

For age $a$, hold the fields and rotation path fixed. The launch velocity traced back from $(x,v)$ has the form $V=Ov+D$ with $O$ orthogonal and independent of $(x,v)$, and $|D|\le C A(1+a)$ by (10) and (2). For the Gaussian and each of its first two derivatives, every point between $Ov$ and $V$ has decay bounded by $C_p(1+a)^p\langle v\rangle^{-p}$, using $\langle v\rangle\le 2(1+|D|)\langle Ov+\tau D\rangle$ for $0\le\tau\le1$. Thus $|M(V)-M(v)|\le C_p A(1+a)^{p+1}\langle v\rangle^{-p}$. Integrate with weight $re^{-ra}$ and include the atom of mass $e^{-ra}$ at the initial age if present. This proves the first term of (11) and, by choosing $p>3$, gives $\|E_x\|_\infty\le C A$.

In the metric $|\delta x|+\eta|\delta v|$ for path variations, rotations are isometries. The backward variation over age $a$ costs at most

$$
 \exp\{a/\eta+\eta[C Aa+\ell A(a+2)]\}.
$$

Choose $\eta=4/r$ and $A$ sufficiently small for this to be at most $C_\eta e^{ra/2}$. In the variation of $D$ the free rotation has already been removed. Integrating $(E_x+F_x)\delta x$ along the characteristic in the rotating frame bounds the derivative of $D$ by $C_\eta A(1+a)e^{ra/2}$. Use $O^\top\nabla M(Ov)=\nabla M(v)$ and the derivative bounds just given in the chain rule for $M(V)$. The remaining age integral is bounded by integrals of polynomials times $e^{-ra/2}$, uniformly including any initial atom. This proves (11), with weak derivatives obtained equivalently by difference quotients. In particular the estimate does not assume a Gaussian tail on the stationary response.

### 3.3. Keeping the field cancellation in a weaker norm

Choose $w(v)=\langle v\rangle^{-12}$, $D_\epsilon=M+\epsilon w$ for $\epsilon>0$ and define

$$
 X^2(a,U)=\sigma^2\left\langle\int |a|^2/D_\epsilon\,dv\right\rangle+
 \langle U^2\rangle/\kappa .
$$

Here $U$ denotes a field difference in the original electric units. We have $K_\epsilon=\sup|\partial_u\log D_\epsilon|<\infty$. The use of $\epsilon>0$ allows a tail heavier than Gaussian and bounds this logarithmic derivative.

For another solution $f$ with the same forcing take $a=f-f_*$, $U=E_f-E_*$. In transport with the field of $f$, the additional right side for $a$ is
$UuM/\sigma^2-U\partial_u(f_*-M)$ besides scattering and removal. Pair with $\sigma^2 a/D_\epsilon$ and pair the field equation with $U/\kappa$. Scattering is dissipative in the radial weight. The uncancelled current term is

$$
 -\left\langle U\int u a(1-M/D_\epsilon)\,dv\right\rangle .
$$

Since $(D_\epsilon-M)^2/D_\epsilon\le\epsilon w$, its absolute value is at most $c_\epsilon X^2$, $c_\epsilon=\omega(\epsilon\int u^2 w\,dv)^{1/2}/(2\sigma)$. The term containing the reference derivative is bounded by $C_\epsilon A X^2$ from (11), with $p=12$. Integrating the transport by parts gives

$$
 \tfrac12(X^2)'\le
 \left[-r+c_\epsilon+C_\epsilon A+
 \tfrac12 K_\epsilon(\|E_f\|_\infty+\|F\|_\infty)\right]X^2 . \tag{12}
$$

This estimate for nonsmooth $a$ also follows by the ordinary squared-norm chain rule along the characteristics of $f$, with velocity cutoffs and the envelopes above. No derivative of $f$ is required.

Fix $\epsilon$ with $c_\epsilon<r/4$. By (10), the time integral of the field and forcing over a length $a_0$ is at most $C A(a_0+2)+\lambda Y(s)/r$. Decrease the positive threshold for $A$ until the loss in the coefficient of $a_0$ besides $c_\epsilon$ is at most $r/4$. This yields

$$
 X(t)\le C(Y(s))\,e^{-r(t-s)/2} X(s). \tag{13}
$$

For comparing two $M$ launches at different past times, the earlier launch already has a bounded $Y$ and uniformly bounded norm at the later launch. Thus the solutions converge as the launch time tends to $-\infty$, uniformly on compact time intervals in $X$. The limit is nonnegative and has mass one. The fields converge uniformly by the sawtooth formula. The bound (11) passes by weak compactness on compact sets, and passing to the weak equation with bounded test functions of compact velocity support gives the characteristic solution by the uniqueness argument of §2. Applying (13) arbitrarily far into the past gives uniqueness for complete solutions by their common envelope. This proves the stability claim and gives a stationary response under integer shifts. Randomizing the cycle origin gives the bar in (3).

## 4. Linear response with a controlled nonlinear remainder

Write $F=A F_1$ and denote the complete linear response by $(g,Z)$, now using field units $Z=E_{\rm lin}/\omega$. The equations are

$$
\begin{aligned}
 (\partial_t+u\partial_x+\Omega(e\times v)\cdot\nabla_v)g
  &=\nu(P-I)g-rg+(\omega Z+F_1)b_v,\quad b_v=uM/\sigma^2,\\
 \dot Z&=-r Z-\omega(j_g-\langle j_g\rangle),\quad
 j_g=\int ug\,dv .
\end{aligned}
\tag{14}
$$

Use the norm $\|(g,Z)\|^2=\sigma^2\langle\int |g|^2/M\,dv\rangle+\langle|Z|^2\rangle$ on fields of zero spatial mean. The free flow acts unitarily, the field coupling is bounded skew-adjoint and the bounded scattering part is dissipative. The linear propagator is constructed by the convergent time-ordered expansion about the free flow on finite intervals. The norm identity first on the generator domain, then by density, gives contraction at rate $r$. Integration from the infinite past against $(F_1 b_v,0)$ defines the response since the integrated forcing is uniformly bounded per period. The linear Gauss constraint $Z_x=\omega\int g\,dv$ propagates from zero by the continuity equation, with its defect decaying at rate $r$. Rotations around the guide axis preserve the forcing and the equations, so this response is gyrotropic.

The linear propagator is also exponentially stable in $X(g,\omega Z)$ from §3 with fixed small $\epsilon$, since only the residual $c_\epsilon$ enters its energy estimate. For $a=f_*-M-A g$ and $U=E_*-A\omega Z$, subtract (14) from (1). The equation for the remainder is exactly the linear equation with additional velocity-density source $-(E_*+F)\partial_u(f_*-M)$ and no field source. From (10)–(11) the integrated norm of this source on any unit interval is $O(A^2)$. The past convolution in $X$ now gives

$$
 X(a,U)\le C A^2,\quad
 \mathcal P=A^2 P_2+O(A^3),\quad \mathcal Q=A^2 Q_2+O(A^3),\quad
 P_2=\overline{\langle j_g F_1\rangle},\quad Q_2=r\overline{\langle Z^2\rangle}. \tag{15}
$$

Here the current is a bounded functional into spatial $L^2$ because $\int u^2D_\epsilon\,dv<\infty$. For the input remainder use the integrated forcing bound, rather than its instantaneous maximum. The constants are uniform as in §3. Angular scattering can also be varied continuously on complete responses. In (12) a change $\Delta\nu$ adds a source of norm at most $C A|\Delta\nu|$ by (11) and $PM=M$. Integrating the resulting inhomogeneous norm inequality from the past gives an $O(A|\Delta\nu|)$ bound. No estimate here is uniform as $r$ tends to zero.

### 4.1. Reduction to one pulse

Use the imaginary part of a complex mode with phase $kx+\theta$ for the sine convention. On one mode omit $-rI$ temporarily and use the Hilbert space in (14) with the spatial integral removed. Take the inner product linear in its second argument. With $p=(0,1)$ and $b=(b_v,0)$ orthonormal, define

$$
 T_k(g,z)=(-iku g+\nu(P-I)g+\omega z b_v,\ -\omega\int u g\,dv),\quad
 S_k(t)=e^{tT_k}.
$$

The gyro term is zero on this subspace. This is the full kinetic and scalar field space, before imposing Gauss's law. The auxiliary vector $p$ need not satisfy the constraint. The physical impulse $b$ does, and evolution preserves it. Write

$$
 J(t)=(b,S_k(t)b),\qquad H(t)=(p,S_k(t)b),\qquad
 \phi(t)=(p,S_k(t)p),\qquad t\ge0.
$$

These are real because the isometric conjugation $(g(u,v_\perp),z)\mapsto(-\overline{g(-u,v_\perp)},\bar z)$ commutes with the semigroup and fixes $p,b$. We have $T_k p=\omega b$, $T_k^*p=-\omega b$, and

$$
 \phi'=\omega H,\quad H'=-\omega J,\quad
 \|T_k b\|^2=3 k^2\sigma^2+\nu^2+\omega^2. \tag{16}
$$

Let $Y_{k,d}(t)=g_d*(\mathbf1_{t\ge0}e^{-rt} S_k(t)b)$ be the isolated response and $Z_{k,d}=(p,Y_{k,d})$. Zero-extend all causal kernels. Independent uniform phases remove cross terms of distinct pulses including past pulses of the same mode. Integrating over cycle phase turns the sum over past periods into the integral of each single-pulse kernel over all nonnegative ages. The exponential bound and $\int g_d=1$ justify the summation. The factor $1/2$ comes from spatial averaging. In particular

$$
\begin{aligned}
 P_2&=\tfrac12\mathbb E_{m,d}\int_{s<t}g_d(t)g_d(s)e^{-r(t-s)}J(t-s)\,ds\,dt,\\
 Q_2&=\tfrac r2\mathbb E_{m,d}\int |Z_{k,d}|^2dt,\\
 P_2&=\tfrac12\mathbb E_{m,d}\int
 [r\|Y_{k,d}\|^2+\nu\|(I-P)(Y_{k,d})_v\|_v^2]\,dt .
\end{aligned}
\tag{17}
$$

The last identity follows by integrating the norm balance for each pulse, with the velocity norm weighted by $\sigma^2/M$. Here $(Y_{k,d})_v$ denotes the density component. As $H'(0)=-\omega$, the field starts with a nonzero response for every duration. Hence $P_2\ge Q_2>0$ and $q_h=Q_2/P_2$.

### 4.2. The finite-pulse ceiling and its sharpness

Write $j_Y=(b,Y_{k,d})$ and $Z_Y=Z_{k,d}$. Then $\dot Z_Y+rZ_Y=-\omega j_Y$, so

$$
 \omega^2\int|j_Y|^2=\int|\dot Z_Y|^2+r^2\int |Z_Y|^2 .
$$

The first term is strictly positive. Since $\|(Y_{k,d})_v\|_v\ge |j_Y|$, (17) proves the first bound in (5).

Set $b_0=\sqrt{r^2+\omega^2}$ and $Y_*=(r b-\omega p)g_d/b_0^2$. This solves the stationary equation with instantaneous forcing when streaming and scattering are omitted. In the actual equation the residual is bounded in time $L^2$ by
$\|g_d'\|_2/b_0 + r(\nu+\sqrt3 |k|\sigma)\|g_d\|_2/b_0^2$,
using (16). Convolution with the full damped propagator costs at most $1/r$. With $\|\cdot\|_*$ denoting $L^2$ in time and marks with Hilbert norm inside,

$$
 \frac{\|Y-Y_*\|_*}{\|Y_*\|_*}
 \le \frac{D}{r}+\frac{\nu+\sqrt3\ell\sigma}{b_0},\quad
 D^2=\frac{10\mathbb E d^{-3}}{\mathbb E d^{-1}}.
$$

At fixed $r/\omega$, $h,\beta,\ell,\sigma,\nu$ this tends to zero as the frequency scale grows. The elastic term in (17) is then at most $\nu/r$ times the other term there. The field norm fraction of $Y_*$ is $\omega^2/b_0^2$. This proves sharpness in the stated sense. The constants in the nonlinear expansion need not be uniform along this family.

## 5. The short-pulse ceiling

Since $|J|\le1$ and $\|(e^{-rt}S_k(t)-I)b\|\le t(r+\|T_k b\|)$,

$$
 1-h C\le4P_2\le1,\qquad C=r+\sqrt{3\ell^2\sigma^2+\nu^2+\omega^2}. \tag{18}
$$

The factor $1/4$ includes the time ordering of the two integrals in a pulse. In (17) apply the causal $L^2$ approximate identity as $h\downarrow0$. Translation continuity of $e^{-r\cdot}H$ with zero extension gives convergence uniformly for $0<d\le h$ at each of the finitely many modes. Young's inequality also gives $4Q_2\le\rho$, where

$$
 \rho=\mathbb E_m\,\rho_k,\qquad
 \rho_k=2r\int_0^\infty e^{-2rt}|H(t)|^2\,dt . \tag{19}
$$

Replacing a pulse by a delta at the outset could miss the input normalization.

### 5.1. A positive-definite kernel even with scattering

Extend $\phi$ evenly to the real line. It is positive definite. Indeed, for ordered times $t_1,\ldots,t_n$ embed the initial Hilbert space isometrically by $V_1$ into a larger direct sum. If $S=S_k(t_{i+1}-t_i)$, let

$$
 V_{i+1}=V_i S+W_i(I-S^*S)^{1/2}
$$

with $W_i$ an isometry into a fresh orthogonal summand. Contractivity makes the square root available and $V_{i+1}$ is an isometry. By induction $V_i^*V_j=S_k(t_j-t_i)$ for $j\ge i$. The vectors $V_i p$ give exactly the desired Gram matrix by reality of $\phi$. By [Bochner's theorem](https://math.mit.edu/~sheffield/2016175/Lecture11.pdf#page=12), continuity and $\phi(0)=1$ give a probability measure $\mu$ with

$$
 \phi(t)=\int\cos(\xi t)\,d\mu(\xi),\qquad \int \xi^2\,d\mu=\omega^2.
$$

For the second identity, (16) gives $\phi'(0)=0$ and $\phi''(0+)=-\omega^2$. Apply Fatou to $2(1-\cos(\xi t))/t^2$, then dominated convergence using $\xi^2$. This also justifies differentiation under the integral. Cauchy–Schwarz now yields

$$
 |H(t)|^2=\omega^{-2}\left|\int \xi\sin(\xi t)\,d\mu\right|^2
 \le \int\sin^2(\xi t)\,d\mu .
$$

Integrate against $2r e^{-2rt}$ and use strict concavity in $\xi^2$ to obtain

$$
 \rho_k\le \int \frac{\xi^2}{2(r^2+\xi^2)}\,d\mu
 \le \frac{\omega^2}{2(r^2+\omega^2)}. \tag{20}
$$

Equality would force $\xi^2=\omega^2$ almost surely, hence $\phi(t)=\cos\omega t$, $H(t)=-\sin\omega t$ and $J(t)=\cos\omega t$ by (16). These two components already exhaust the unit norm of the initial state $b$. Contractivity would force $S_k(t)b=b\cos\omega t-p\sin\omega t$. Differentiating at zero contradicts $T_k b=-\omega p+((-iku-\nu)b_v,0)$ for any allowed $k>0$. The same argument excludes equality at positive $\nu$ in the auxiliary zero-mode comparison.

### 5.2. Approach to the ceiling and a finite-width estimate

At $k=\nu=0$ the unconstrained two-coordinate impulse is the oscillator $b\cos\omega t-p\sin\omega t$. Duhamel applied to this known orbit gives

$$
 |H(t)+\sin\omega t|\le t(\nu+\sqrt3\,|k|\sigma).
$$

Indeed only the $b$ component feels the perturbation and $\|u b_v\|_v=\sqrt3\,\sigma$. Multiplying by $e^{-rt}$ and taking $\sqrt{2r}$ times the time $L^2$ norm costs at most $(\nu+\sqrt3\,|k|\sigma)/(\sqrt2 r)$. This proves the sharp supremum of (20) by taking finite wavelengths to infinity at $\nu=0$.

For the finite-width comparison, $y(t)=\mathbf1_{t\ge0}e^{-rt}\sin\omega t$ has $\sqrt{2r}\|y'\|_2=\omega/\sqrt2$ by direct integration. Its zero trace at zero avoids a jump. Translation and the mean time $d/2$ of $g_d$ give $\sqrt{2r}\|g_d*y-y\|_2\le h\omega/(2\sqrt2)$. Combine the two norm estimates using $\|g_d\|_1=1$, square the positive part and use (18)–(20). Thus

$$
 \tfrac12\left[\frac{\omega}{\sqrt{r^2+\omega^2}}
 -\frac{\nu+\sqrt3\ell\sigma}{r}-\frac{h\omega}{2}\right]_+^2
 \le q_h\le
 \frac{\omega^2}{2(r^2+\omega^2)(1-h C)} \quad(h C<1). \tag{21}
$$

The lower bound alone imposes no restriction on $hC$.

For example, take $r=0.1$, $\omega=\sigma=1$, $\Omega=10^5$, $L=2000\pi$, $m$ uniform on $1,2,3$, $\beta=4$, $h=0.01$, $0\le\nu\le0.001$. The inequalities in [check.py](check.py) yield $0.43<q_h<0.501$. By (15) and the strictly positive uniform lower bound in (18) these strict bounds also hold for the nonlinear fraction for sufficiently small positive $A$, uniformly over this scattering interval. For the same modes with $\nu=0$ the [independent mode enclosure](certificate.md) gives

$$
 0.4950426405\le\rho\le0.4950426450,\qquad
 \sup_L\rho=50/101
$$

with $r,\omega,\sigma$ and mode probabilities held fixed. This numerical interval concerns the ordered limit in (19) only.

## 6. Interpretation

Rapid replacement in the earlier construction suppresses the stationary field drain. A plasma with a longer residence time in plasma units can divert much of the input into that drain. At short duration the impulse excites the kinetic coordinate first. At long duration in plasma units the field can nearly balance the drive. This difference accounts for the factor of two between the sharp weak-drive ceilings. The [finite-drive argument](ages.md) also shows that in the fast-response limit the total power decreases like $1/r$. None of these budgets implies collision-independent thermalization of a closed plasma.
