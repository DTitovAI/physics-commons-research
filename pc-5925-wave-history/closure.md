# Correlation closure versus repeated averaging in a collisionless electron wave

## 1. Which question is answered?

We give conditions for an exact causal closure of the **full spatially averaged velocity distribution**, a rate and stationary-state test, and a specified evolution of effective level volumes. We also solve a distinct protocol that erases correlations after each measurement. The two protocols have different relaxation clocks and can predict different stationary means even as the measurement spacing tends to zero.

This is a conditional answer. The example is a nonlinear invariant class of periodic electron Vlasov–Poisson with a self-consistent, time-independent wave in its rest frame. The tagged deviations evolve linearly there. Trapped and both directions of passing particles are present in the deviations. Transverse velocities are resolved. Integrating those velocities out would erase the effect. No assertion about generic turbulent decorrelation or the stability of this wave is needed.

## 2. A self-consistent wave with an active mean equation

Use periodic slab symmetry in three space dimensions, set the longitudinal period to $2\pi$, $u=v_z$, and $s=\pi |v_\perp|^2$. For gyrotropic data the transverse velocity measure integrates as $ds$. Use the potential-energy sign for the electron, $F=-\phi'$ for longitudinal acceleration, and normalized equations
$$
 \partial_t f+u\partial_z f+F\partial_u f=0,\qquad
 \phi''=10-\int_{\mathbb R}\int_0^\infty f\,ds\,du .
$$
Uniform ions supply the 10. Write $\langle\cdot\rangle$ for the normalized spatial average. The flux in $\partial_t f_0=-\partial_u J$ is $J=\langle F(f-f_0)\rangle$ since $\langle F\rangle=0$. This fixes the charge sign in the field correlation.

Set $\phi=-\cos z$, $F=-\sin z$ and $e=u^2/2+\phi(z)$. For $e\ge-1$ use
$$
 B(e)=\frac{1}{\sqrt2\,\pi}\int_6^7
 {\bf1}_{b>e}\frac{10-b+2e}{\sqrt{b-e}}\,db.
$$
Here and below integrals with a cutoff are taken only on its support. This nonnegative function is bounded, compact on the accessible energy axis and smooth positive below 6. At $\phi=v\in[-1,1]$ the velocity integral uses $\sqrt2\,de/\sqrt{e-v}$. For each $b$, the arcsine weight on $[v,b]$ has mass $\pi$ and mean $(v+b)/2$. It yields $10-b+v+b=10+v$ after normalization. Thus Poisson holds exactly.

Let $w\in C^\infty(\mathbb R)$ be positive on $(-1/2,1/2)\cup(2,7/2)$ and zero elsewhere. Use, for $0\le s\le1$,
$$
 f=B(e)+\epsilon w(e) h(t,z,u,s),\qquad
 \int_0^1 h(0,z,u,s)\,ds=0 .
$$
Take $f=0$ for $s>1$. Use real bounded smooth initial $h$ and sufficiently small $|\epsilon|$ for positivity. It suffices that $h$ be smooth on a neighborhood of the occupied regular bands. Advect $h=U_t h(0)$ by pullback along the Hamiltonian flow for time $-t$. The tag constraint persists pointwise, the parallel marginal remains $B$, and the wave solves the full equations for all time. The cutoff background is a weak solution by measure-preserving transport. The perturbations are smooth on their support. A common spatial translation, or a Galilean boost with its corresponding shift in observed velocity, gives the same calculations in the wave frame.

Use the Hilbert space with measure $w(e)\,dz\,du\,ds/(2\pi)$ on these bands, $0<s<1$. The $U_t$ are strongly continuous unitaries. Define
$$
 p(u)=\langle w\rangle,\quad P h=\langle w h\rangle/p,\quad Q=1-P,\quad
 R h=P(F h),\quad V=\operatorname{ran}P=L^2(p\,du\,ds).
$$
Values where $p=0$ are immaterial. The projected trapped interval $|u|<\sqrt3$ overlaps the two passing intervals $\sqrt2<|u|<3$. Thus $p>0$ exactly on $(-3,3)$. $P$ is the orthogonal conditional expectation. Identify elements of $V$ with their spatially constant lifts. Write
$$
 m(t)=P h(t),\qquad j(t)=R h(t),\qquad
 f_0=\langle B\rangle+\epsilon p m,\quad J=\epsilon p j,\qquad
 \partial_t(p m)=-\partial_u(p j).
$$
The background flux vanishes by reflection, as does $RP$. All rates below concern the measurable **densities** $p m,p j$ unless a norm is specified otherwise.

**Preparation condition.** Initially $h(0)=a(u,s)\in V$ with zero tag mean. This fixes an explicit lift from the initial spatial mean, with no unknown phases. It does not assert $f$ is spatially constant. Without information about the lift a single instantaneous mean cannot suffice: $h(0)=\pm F(z)c(u)(2s-1)$ has identical initial means by reflection and opposite initial fluxes $\pm\langle w F^2\rangle c(u)(2s-1)$ in reduced density units. Choose $c$ smooth nonzero with compact support inside $(-3,3)$ so that the divergences differ as well.

## 3. A causal, testable operator from correlations

Choose any spacing $\Delta>0$, $U=U_\Delta$. For $\delta\in[0,\Delta)$ define
$$
 C(t)=P U_t|_V,\quad D(t)=R U_t|_V,\quad
 K_\ell=P U(QU)^\ell|_V,\quad B_{\delta,\ell}=R U_\delta(QU)^\ell|_V .
$$
For example $\langle b,C(t)a\rangle_V$ and $\langle b,D(t)a\rangle_V$ are two-time phase-space correlations of $b$ and $F b$, respectively, with the transported test $a$ in the fixed invariant weight. They can be computed by single-orbit quadrature for **test functions**, independently of the preparation. This uses a continuum of velocity observables. No finite set of fitted parameters is posited.

With $m_n=m(n\Delta)$,
$$
 \boxed{m_{n+1}=\sum_{\ell=0}^{n}K_\ell m_{n-\ell},\qquad
 j(n\Delta+\delta)=\sum_{\ell=0}^{n}B_{\delta,\ell} m_{n-\ell}.}           \tag{1}
$$
Indeed $h_n=m_n+QU h_{n-1}$, with $h_0=m_0$. Expand and apply $PU$ or $R U_\delta$. At off-grid times obtain the mean by the same formula with $P$ in place of $R$. An unprepared initial $Qh_0$ adds the corresponding image of $(QU)^n Qh_0$ to each right side. Dropping that source generally fails by §2.

The kernels themselves follow from correlations. Set $C_n=C(n\Delta)$ and use hats for series in $z$ with the index as power. Then
$$
 \widehat C=I+z\widehat K\widehat C,\qquad
 \sum_{n\ge0}D(n\Delta+\delta)z^n=\widehat B_\delta\widehat C.
$$
The constant coefficient $I$ gives triangular recovery to any finite lag. More strongly, if $|z|=r<1$, the compression of $(I-zU)^{-1}$ has real part at least $I/(1+r)$ by the unitary spectral theorem. The same bound for its adjoint implies surjectivity (closed dense range), so $\|\widehat C^{-1}\|\le1+r$. For $b\in V$ let $y=(I-zQU)^{-1} b$. Orthogonality gives
$$
 (1-r^2)\|y\|^2+r^2\|P U y\|^2=\|b\|^2 .
$$
Hence $\|\widehat B_\delta\|\le 1/\sqrt{1-r^2}$, since $|F|\le1$. By Fourier Parseval this bounds the gain from errors in supplied mean histories to flux errors in the norm $(\sum r^{2n}\|x_n\|_V^2)^{1/2}$ for $0<r<1$. It does not bound errors from fitting the kernels. Also $\sum_{\ell\ge0}\|K_\ell b\|^2\le\|b\|^2$ by telescoping the orthogonal split of $U(QU)^\ell b$. These identities concern the full exact memory. Its long-time contribution need not be small.

## 4. The stationary states and the cost of erasing correlations

For each energy in the lower band use the single trapped orbit. In the higher band use the two signed passing orbits separately. Write $\Pi$ for time averaging on each orbit at fixed $s$, with measure $|dz|/|u|$ divided by period $T$. This is orthogonal projection since the phase measure in orbit coordinates is $w(e)T(e)\,de\,d\vartheta\,ds/(2\pi)^2$, with the angle $\vartheta$ increasing at $\Omega(e)=2\pi/T(e)$. The usual Jacobian follows directly by changing $u$ to $e$ on each leg.

For trapped orbits substitute $\sin(z/2)=\sqrt{(1+e)/2}\sin v$ to get
$$
 T_T=4\int_0^{\pi/2}\left(1-\tfrac{1+e}2\sin^2 v\right)^{-1/2}dv.
$$
For passing orbits $T_P=\int_0^{2\pi}[2(e+\cos z)]^{-1/2}dz$.
Thus $\Omega_T'<0$ and $\Omega_P'>0$, analytic and bounded away from zero in magnitude on the respective closed bands. The angles may be fixed by a transverse crossing at $z=0$ with the selected direction. On the trapped orbit take the positive crossing. Smooth dependence of flow and return time gives smooth circle coordinates even at the turns.

For arbitrary initial $h_0$ on these bands the invariant densities are functions of the connected orbit and $s$. The transport converges weakly to $\Pi h_0$. Indeed, finite angular Fourier sums reduce every nonconstant mode to an oscillatory integral in a strictly monotone frequency with integrable density. Apply Fourier decay and then approximate in $L^2$. The mean tends to $P\Pi h_0$ and the flux to zero, since $F$ is odd in $z$ and the orbit label at fixed $u$ is unchanged under $z\mapsto-z$. Section 5 proves strong density rates. For the prepared data the limiting spatial distribution is therefore
$$
 f_{0,\infty}=\langle B\rangle+\epsilon\,p P\Pi a .
$$
This is the mean of an actual stationary Vlasov distribution. It need not be a fixed point if used to **restart** the law with the original lift.

Now erase the hidden part after every step by replacing $h$ by $P h$. This preserves positivity for the same uniform smallness bound and keeps the tag constraint. The mean evolves by $C(\Delta)^n$. Reflection $z\mapsto-z$ reverses the flow and fixes $V$, so $C(\Delta)$ is a self-adjoint contraction. Its eigenvectors at $+1$ or $-1$ must satisfy $U_\Delta a=\pm a$ by equality in projection. For each nonzero angular mode the resonant energies form a null set by strict monotonicity. Thus there is no $-1$ eigenvector and the $+1$ eigenspace is $V\cap\operatorname{ran}\Pi$. Each such $a$ is independent of $u$ at fixed $s$: invariance implies $F\partial_u a=0$ in distributions on the bands, and for every interior $u$ there is an open patch of $z$ with $w>0$ and $F\ne0$. The projected interval is connected. The same space describes prepared data with time-independent mean, by norm equality, or with $P\Pi a=a$.

By the spectral theorem
$$
 C(\Delta)^n a\longrightarrow \bar a(s)=\frac{\int p a\,du}{\int p\,du}
 \quad\text{strongly in }V\text{ for every }\Delta>0.
$$
For $a=u(2s-1)$ this is zero. In contrast $\langle a,P\Pi a\rangle_V=\|\Pi a\|^2>0$, since the passing-orbit means of $u$ are $\pm 2\pi/T_P$. Thus the stationary bias is nonzero **independently of the spacing**. This comparison rules out this specific instantaneous reset, without excluding other reduced models with additional state.

## 5. Exact strong relaxation constants

Write $M=p m$, $N=p j$, $M_\infty=pP\Pi h_0$. For a smooth perturbation let $A_n(e,s)$ be the $n$th angular coefficient of $w(e)h_0$, using the convention $\sum_n A_n e^{in\vartheta}$, with branch labels implicit. At $z_i=0,\pi$ put $e_i=u^2/2+\phi(z_i)$, and only use terms on the supported orbit branch. Define for $n\ne0$
$$
 b_{in}(u,s)=
 \frac{ A_n(e_i,s)
  \exp\{in\vartheta(z_i,u)-i\frac{\pi}{4}\operatorname{sgn}(n\Omega'(e_i)\phi''(z_i))\}}
 {\sqrt{2\pi |n\Omega'(e_i)\phi''(z_i)|}},\qquad
 c_i(u)=-\frac{\Omega(e_i)}{u\Omega'(e_i)} .
$$
Zero-extend the products by the smooth energy cutoffs. Wherever an extremum contributes, $|u|$ is bounded away from zero. With $S_d(t)=\sum_{i,n\ne0} d_i b_{in} e^{-in\Omega(e_i)t}$, the expansions uniform in velocity are
$$
 M-M_\infty=t^{-1/2}S_1(t)+O(t^{-3/2}),\qquad
 N=t^{-3/2}S_c(t)+O(t^{-5/2}).                                      \tag{2}
$$
Consequently, in unweighted $L^2(du\,ds)$,
$$
 \lim_{t\to\infty} t\|M-M_\infty\|_2^2 =\sum_{i,n\ne0}\|b_{in}\|_2^2,\qquad
 \lim_{t\to\infty} t^3\|N\|_2^2 =\sum_{i,n\ne0}\|c_i b_{in}\|_2^2.       \tag{3}
$$
Both constants are strictly positive for every smooth nonstationary perturbation, in particular for every prepared $a$ depending nontrivially on $u$ in the observed interval. The physical squared norms acquire the factor $\epsilon^2$.

**Proof.** At fixed $u$ the time phase of a mode is $-n\Omega(u^2/2+\phi(z))$. The only critical points on support are the two candidate extrema above. Use the one-dimensional stationary phase formula with large parameter $|n|t$ and normalized measure $dz/(2\pi)$. At a critical point the second derivative of the phase divided by $|n|$ is $-\operatorname{sgn}(n)\Omega'\phi''$, giving exactly $b_{in}$. Uniformity follows by localizing on slightly larger regular bands, on which the twist has a positive lower bound. Near each extremum use the smooth quadratic coordinate given by the signed square root of twice the absolute phase difference (with $|n|$ removed). Away from them integrate by parts. Cutoffs vanish to all orders at the band edges. Amplitudes and each fixed number of their derivatives decay faster than any power of $|n|$ after accounting for the polynomial costs of the angular factors. This justifies summation of the remainders. For the flux the zero mode integrates to zero. For each other mode, with $A=A_n e^{in\vartheta}$, integrate once on the circle:
$$
 \int -\phi' A e^{-in\Omega t}\,dz =
 -\frac1{\mathrm i\, n\, t}\int \partial_z(A/\Omega')\, e^{-in\Omega t}\,dz .
$$
At an extremum the energy derivatives vanish in this amplitude and $u\partial_z\vartheta=\Omega$ since the acceleration is zero. This gives $c_i$ with its sign. The leading terms agree with $\partial_t M=-\partial_u N$.

For (3) we must exclude constant phase differences. At a single extremum different harmonics have nonconstant differences. Put $x=u^2/2$. The passing intervals for the two extrema are $3<x<9/2$ and $1<x<5/2$, disjoint. The only overlap of distinct extrema uses the trapped frequency at $x-1$ and a passing frequency at $x+1$. A constant linear combination with both integer multipliers nonzero on an interval would extend analytically to $0<x<2$. As $x\uparrow2$, the passing frequency is analytic through that endpoint. The trapped frequency tends to zero more slowly than $2-x$: in $T_T$ the endpoint integral is comparable to $\int_0^1 ((2-x)+v^2)^{-1/2}dv$ after measuring $v$ from $\pi/2$. A constant combination is impossible. The off-diagonal integrals therefore tend to zero by splitting at the isolated critical points of real analytic phase differences, discarding sets of small mass and changing variables on monotone pieces. Absolute summability handles all harmonics. Finally every energy on every branch occurs at the potential minimum for some $u$ of the required sign. A nonzero nonconstant mode contributes positively there. This proves (3).

## 6. Filtered level volumes

Work on a fixed finite velocity box containing the support, e.g. $-4\le u\le4$, $0\le s\le1$, with normalized spatial measure when present. No collisions or vanishing-collision limit are used. The fine distribution of density values is invariant by incompressible transport. Our filter is **spatial averaging alone**, without iterated lifting. Push forward $du\,ds$ by $f_0$ to obtain $\rho_t$. The entire curve is computable from (1). For smooth tests $q$ the exact weak budget is
$$
 \frac{d}{dt}\int q(\eta)\,d\rho_t(\eta)=\int q''(f_0)\,\partial_u f_0\, J\,du\,ds .
$$
Integrate the mean equation by parts on the active region, where $\langle B\rangle$ is smooth because $e\le 11/2<6$. Elsewhere $J=0$ and the background is unchanged. No monotonicity has been assumed.

For smooth $q$, (2)–(3) give the weak expansion
$$
 \int q\,d(\rho_t-\rho_\infty)
 =\frac{\epsilon^2}{2t}\sum_{i,n\ne0}\int q''(f_{0,\infty})|b_{in}|^2du\,ds+o(t^{-1}).
$$
Indeed, the linear term paired with the smooth limiting weight decays faster than every inverse power by integration in energy in the original phase integral, since $\Omega'\ne0$ on the bands. The same cross-term argument gives the weighted quadratic limit. The integrated cubic remainder is $O(t^{-3/2})$. This includes the exact leading coefficient of the filtered quadratic Casimir. There is no claim about differentiating this asymptotic or convergence of every sharp histogram bin whose boundary carries mass.

## 7. A different clock for repeated erasure

There is also a precise small-spacing limit of the reset protocol. Write $s$ for the fixed velocity label as before, $\tau$ for the new time and $D_*(u)=\langle w F^2\rangle$. Then
$$
 C(\Delta)^{\lfloor t/\Delta\rfloor}a\longrightarrow a,\qquad
 C(\Delta)^{\lfloor\tau/\Delta^2\rfloor} a\longrightarrow e^{-\tau L} a
 \quad\text{strongly in }V .
$$
Here $L\ge0$ is the self-adjoint form realization of
$$
 -\frac{1}{2p}\partial_u(D_*\,\partial_u),\qquad
 \mathcal E(b)=\frac12\int D_*|\partial_u b|^2du\,ds.
$$
The form domain is $V\cap\operatorname{Dom}G$ where $G$ generates $U_t$ on the weighted phase space. This specifies the endpoint realization without assuming uniform ellipticity. In fact $G b=-F\partial_u b$ on $V$ by testing locally in the bands. The distributional identity and a patch with $F\ne0$ above each interior velocity give local weak $u$ derivatives in $L^2$. For compactly supported smooth tests the displayed differential expression follows by integration by parts. The form is closed by closedness of $G$ and is densely defined by smooth tests.

**Proof of the limits.** The bounded nonnegative operators $L_\Delta=(I-C(\Delta))/\Delta^2$ have forms
$$
 \mathcal E_\Delta(b)=\frac12\|(U_\Delta-I)b/\Delta\|^2 .
$$
For $b$ in the form domain these converge to $\mathcal E(b)$. If $b_\Delta\rightharpoonup b$ in $V$ and the forms are bounded, take a weakly converging subsequence of the difference quotients. Pairing with tests in $\operatorname{Dom}G$ identifies the limit as $Gb$ by skew adjointness. This gives the lower-limit inequality also on any subsequence realizing the liminf. In particular, minimizing $\mathcal E_\Delta(b)+\|b-f\|^2$ gives strong convergence of the resolvents at $-1$. Indeed minimizers are bounded, every weak limit minimizes the limiting functional by testing against its minimizer, and convergence of the minimum together with the two lower bounds forces convergence of the squared distances to $f$. Continuous functions vanishing at infinity then converge in the strong functional calculus by polynomial approximation in $(1+x)^{-1}$.

On bounded spectral intervals $(1-\Delta^2 x)^{\lfloor\tau/\Delta^2\rfloor}$ converges uniformly to $e^{-\tau x}$. On the remaining spectrum $0\le x\le2/\Delta^2$ its modulus is at most one. For fixed form-domain input the mass above $K$ is bounded by $\mathcal E_\Delta(b)/K$, uniformly small for large $K$. This proves the diffusive limit, with extension by density. The same argument at fixed physical time gives the identity limit. In particular infinitely frequent erasure on the physical clock does not approximate the collisionless relaxation.

**Rate on the diffusive clock.** The best uniform $V$-norm decay exponent on deviations from $\bar a(s)$ is the Rayleigh infimum
$$
 \lambda_*=\inf_{b\ne0,\ \bar b=0}\mathcal E(b)/\|b\|_V^2,\qquad
 0<\lambda_*\le\frac{\int D_*\,du}{2\int p u^2\,du},
$$
with $b$ in the form domain. The upper bound uses $u$ and the spectral theorem gives the optimal exponent. For positivity, periodic integration of $\partial_z(w(e)\sin z)$ gives
$D_*'(u)=-u\langle w\cos z\rangle$. For $u\ge b_0=\sqrt8$ the support requires $\cos z>1/2$, so $-D_*'\ge p$ there. At fixed $s$ set $q=b(u,s)-b(b_0,s)$. On $[b_0,R]$ with $R<3$, integration by parts drops a nonpositive endpoint term and gives
$$
 \int p |q|^2\le 2\left(\int p|q|^2\right)^{1/2}
                      \left(\int D_*|\partial_u b|^2\right)^{1/2}
$$
using $D_*\le p$. Let $R\uparrow3$. Reflect for the other edge. On the central compact interval $D_*$ has positive minimum, so the fundamental theorem of calculus and Cauchy–Schwarz bound every squared difference from $b(0,s)$ by $b_0\int D_*|b_u|^2/\min_{[-b_0,b_0]}D_*$. Combine the three intervals and minimize over the subtracted constant. Integrating over $s$ proves the gap. This exponential estimate concerns the altered protocol alone. The original collisionless law (1) has (3) instead.
