# A small-energy inward-moving vortex pair in the no-slip disk

## 1. Statement and quantifiers

Denis Titov

The uniform local bound in [PC-5892](https://openrsi.foundation/openrsi-physics/commons/p/PC-005892/) is false under the initial-data assumptions as written. Take the unit disk, any fixed $T>0$, $K=\{|x|\le 1/3\}$, and $J(x_1,x_2)=(-x_2,x_1)$. There are smooth divergence-free no-slip data, zero in an initial collar, whose unforced no-slip solutions satisfy
$$
 u^\nu\longrightarrow Jx\quad\text{in }L^\infty_t L^2_x([0,T]\times D).
$$
On every interior compact the initial vorticity is eventually identically 2. Write $R=\log^{\circ4}(1/\nu)$ (four iterated natural logarithms). There are times $t_\nu\to0$ at which for each fixed $1<p<\infty$
$$
 \int_K|\omega^\nu(t_\nu)|^p
 =\big(2\|f\|_p^p+o(1)\big)
 R^{2p-2}(\log R)^{-3p/5},                                      \tag{1}
$$
where $f$ is a fixed nonnegative smooth radial unit-mass bump supported in the unit disk. This is a growth rate at the exhibited times, hence also a lower rate for the supremum. The same leading expression holds for the supremum up to the displayed arrival time. No optimal rate over the full fixed interval is asserted.

The pair bringing the concentration into $K$ is prepared in the shrinking near-wall region allowed by the question. This construction does not show that vorticity *created after time zero* at a no-slip wall has this behavior. In particular it leaves that physical mechanism in the discussion following Assumption 1.2 of [Seis, Wiedemann and Woźnicki](https://arxiv.org/abs/2406.05860) open. It answers whether the local bound follows from the hypotheses on the card.

There are three scales. First hold a collar width $a$ fixed, small enough that $30a<1/4$. Use a core radius $r=1/R$, separation $h=(\log(1/r))^{-4/5}$ and circulation magnitude $m=h^{3/4}$. Thus
$$
 r=\exp(-h^{-5/4}),\quad m^2\log(1/r)=h^{1/4},\quad h/m=h^{1/4}.
$$
Only at the end send $a$ to zero sufficiently slowly. Constants with subscript $a$ may be arbitrarily bad in $a$. The argument needs a wall estimate independent of the large interior derivatives. We prove that localization in Section 3. Merely applying a short-time inviscid limit theorem to the entire initial datum would leave a time-scale gap.

## 2. Smooth Euler transport at fixed collar width

Write $y=1-|x|$. Let $V_a$ be $Jx$ times a smooth radial cutoff, zero for $y\le 6a$ and one as a multiplier for $y\ge 7a$. It is a steady Euler swirl. Place two translates of $f_r=r^{-2}f(\cdot/r)$ at
$$
 X_\pm=(1-16a,\ \pm h/2)
$$
with circulations $\mp m$, respectively (upper negative, lower positive). In the convention $u=J\nabla\psi$, $\omega=\Delta\psi$, take $\psi$ the Dirichlet stream function of the two signed bumps. For the initial velocity add to $V_a$ the field $J\nabla(\xi\psi)$ with $\xi=0$ for $y\le 6a$, $\xi=1$ for $y\ge 7a$, smoothly interpolated. The data are smooth and vanish in a neighborhood of the boundary. The cutoff creates a smooth vorticity correction supported in $6a\le y\le7a$ of size $O_a(m)$ in each fixed derivative norm, by separation. The energy norm squared of the added velocity is at most $C m^2(1+|\log r|)+C_a m^2$. Indeed each single Dirichlet bump has Dirichlet integral bounded by the logarithmic potential integral against the bump, using the disk Green function, and the cutoff derivative is away from the supports.

Let $U$ denote the smooth impermeable Euler evolution and $\Omega$ its vorticity. Decompose $\Omega$ into the constant 2, the transport of the remaining background $q$ and the two transported signed bumps. Initially $q$ is supported at $y\le7a$, bounded by $C_a$, and equals $-2$ at $y<6a$. Transport here is by the full common Euler flow. We show that up to
$$
 t_* = 2\pi(1-16a)h/m
$$
the bumps stay in $y>12a$, arrive inside $K$, and $\Omega$ vanishes in $y<5a$.

Use a continuation argument while the two bump supports lie within $h^2$ of their centers of mass, the center difference differs from $h e_2$ by at most $h/10$, the centers have depth greater than $13a$, and the background at initial depth $\le7a$ has moved by less than $a$. In this last region speed is bounded by $C_a$ by the integrable disk kernel and separation. Near the bumps, the velocity due to the background, rotation and all disk image terms is a common smooth field $F$ with $C^1$ bound $C_a$. These statements follow from the disk kernel $Jz/(2\pi|z|^2)$ minus its image at the inversion point. For the velocity bound one may also use the Dirichlet $W^{2,p}$ estimate with bounded $q$. In particular, for either bump the velocity external to its own free-space kernel has Lipschitz constant $L\le C_a+C m/h^2$ on its support ball.

Here is the support estimate in detail. Normalize one transported unsigned bump to probability density $\rho$, and write $x$ relative to its moving centroid. Set $I_j=\int |x|^j\rho(x)\,dx$. The self velocity has zero average and drops from $I_2'$ by antisymmetry and perpendicularity. For either sign,
$$
 I_2'\le 2L I_2,\qquad I_6'\le C L I_6+C m I_2^2.
$$
For the second inequality the external centroid correction is bounded by Hölder. In the symmetrized self term, apart from constants and sign, integrate
$$
 (|x|^4-|z|^4)(x\cdot Jz)/|x-z|^2 .
$$
Subtract $(|x|^2-|z|^2)(x\cdot Jz)$, which integrates to zero by centering. The remainder is bounded by $C|x|^2|z|^2$, using $||x|^2-|z|^2|\le(|x|+|z|)|x-z|$ and $|x\cdot Jz|\le\min(|x|,|z|)|x-z|$. Thus up to $t_*$
$$
 I_2\le C_a r^2 e^{C_a/h},\qquad I_6\le C_a r^4 e^{C_a/h}.
$$
If $b$ is the outer radius, the upper right derivative satisfies
$$
 D^+ b\le 2Lb+C m b^{-3}\big(I_2+\|\rho\|_\infty^{1/2} I_6^{1/2}\big).
$$
Indeed at an outermost particle subtract the constant and linear Taylor terms in the self kernel about the centroid. Their total radial contribution is zero. On $|z|\le b/2$ the remainder costs $CI_2/b^3$. On the complement the subtractions cost the same by the second moment, and the singular integral is bounded by $C\sqrt{\|\rho\|_\infty\int_{|z|>b/2}\rho}$ by splitting at the optimizing distance. Compactness of the initial support gives the indicated maximum derivative inequality. Since $\|\rho\|_\infty=O(r^{-2})$, integration for $b^4$ yields $b^4\le C_a r e^{C_a/h}=o_a(h^8)$.

The two mutual free-space contributions to the centroid velocities are exactly equal by opposite signs and interchange of variables. Thus the difference evolves only under the two averages of $F$, with speed of the difference at most $C_a(h+2h^2)$. It remains $h e_2+o_a(h)$ uniformly. Each mutual velocity is consequently $-m e_1/(2\pi h)+o_a(m/h)$, by the support estimate. The centers therefore follow the horizontal path from $(1-16a,0)$ to zero up to a uniform $o_a(1)$. Together with $C_a t_*=o_a(1)$ for the background this strictly improves all continuation bounds, proving the assertions. For the empty collar use also the inverse flow on $y<5a$, where speed is bounded throughout the bootstrap. At arrival, the two disjoint bumps have unchanged $L^p$ masses by incompressibility, and the background on $K$ is 2. This proves (1) for Euler by the triangle inequality.


## 3. A localized wall estimate

We give details of the viscosity comparison. Denote the no-slip velocity by $v$ and its curl by $w$. For fixed $a$, suppose the initial data vanish for $y<5a$, $\sup_t\|v\|_2\le 4$, and stop provisionally while
$$
 \|w(t)\|_{H^4(A)}\le1,\qquad A=\{a/2\le y\le4a\}.                \tag{2}
$$
On this stopped interval, restricted to $t\le c_a$ for some $c_a>0$, we claim
$$
 \int_{y<a/2}|w(t)|\le C_a,\quad
 |v_\theta|+|v_r|/y\le C_a\quad(y<a/2),\quad
 \|w(t)\|_{C^j(a/5\le y\le 2a/5)}\le C_{a,j}.                  \tag{3}
$$
Here $v_\theta,v_r$ are physical polar components. No constant in (3) uses the core derivatives. The bound 4 suffices for our data by energy dissipation for all sufficiently small $r$ at fixed $a$.

### Analytic estimates used

We use the linear and elliptic estimates of Bardos, T. T. Nguyen, T. T. Nguyen and Titi, [Kinetic and Related Models, DOI 10.3934/krm.2022004](https://www.aimsciences.org/article/doi/10.3934/krm.2022004), numbering as in [arXiv:2111.14782](https://arxiv.org/pdf/2111.14782), Sections 3 and 4.2. We spell out the inputs so the localization can be checked. Take their collar parameter $\delta=a$, fix their sufficiently small scaling $\lambda$, put $\delta_0=\lambda a$, and take $0<\rho_0<\lambda a/4$ sufficiently small. Write $X^k_\rho=W^{k,1}_\rho$ of (3.1)–(3.3), for $0<\rho<\rho_0$. These sum the tangential Fourier norms with exponential weight decreasing linearly in the exponent towards the inner edge, with normal contour $L^1$ and conormal derivatives through order $k$ in $\partial_\theta,y\partial_y$. All fixed scaling factors are absorbed in $C_a$. At the wall write $B^k_\rho$ for the Fourier sum with polynomial weight $(1+|l|)^k$ and exponential weight $\exp(\sigma_\rho |l|)$ of (3.20), in physical angle. We take the coefficient in the exponential sufficiently small so $\sigma_\rho<a/2$ and the real-radius weight in $X$ is $\exp((\sigma_\rho-\epsilon_0 y)|l|)$ with $0<\epsilon_0<2/5$. Explicitly the variables are $(\tilde z,\tilde\theta)=(\lambda y,\lambda\theta)$ and $\alpha=l/\lambda$. The real depth range is $[0,a+\rho/\lambda]$. Thus $\sigma_\rho=\epsilon_0(a+\rho/\lambda)<a/2$ and the collar overlaps the real tail on $[a/2,a+\rho/\lambda]$. The zero Fourier mode of the boundary forcing below vanishes.

* Proposition 3.6, (3.19)–(3.20), for the **domain** Stokes vorticity semigroup and its boundary kernel, gives, for zero initial data, volume input $f$ and flux input $g$ in $\nu(\partial_n+\mathrm{DN})w=g$ (with the source's normal convention), for $k=1,2$,
$$
 \|w(t)\|_{X^k_\rho}
 \le C_a\int_0^t \big(\|f\|_{X^k_\rho}
       +\|f\|_{H^{k+1}(y\ge a/2)}+\|g\|_{B^k_\rho}\big)\,ds.   \tag{4}
$$
This is linear Duhamel, with boundary source paired against the boundary trace of the kernel. On the disk, equivalently, the homogeneous Robin condition in the inward coordinate is $(\partial_y+|l|)w_l=0$. The sign of $g$ will not be needed.
* We use the conormal Cauchy estimate (3.5) and the stream-function bounds in Section 3, including Proposition 3.3 (Biot–Savart), in the form of Lemma 3.4 and the first derivative product estimate following (4.10). For a no-slip stream field $V$ with curl $W$, write $M_j=\|W\|_{X^j_\rho}+\|W\|_{H^4(y\ge a/2)}$. Then
$$
 \|V\cdot\nabla W\|_{X^1_\rho}\le C_a M_1 M_2,\qquad
 \|V\cdot\nabla W\|_{X^2_\rho}\le
 \frac{C_a}{\rho'-\rho}\|V\cdot\nabla W\|_{X^1_{\rho'}}
 \quad(\rho<\rho').
$$
In the second bound the lower orders are included by enlarging $C_a$. For the first, the two coefficients of the conormal transport are the tangential velocity divided by radius and the normal velocity divided by depth, up to signs. The stream estimates bound these in weighted supremum by $C_a M_1$, and their first conormal derivatives by $C_a M_2$. The normal quotient uses incompressibility and zero normal trace, costing one tangential derivative. Leibniz gives the indicated product. We only use these bounds on a field with controlled *entire* Sobolev tail.

### Localizing the nonlinear and boundary inputs

Take a radial $\chi$ equal to one on $y\le 2a$ and zero for $y\ge3a$. The volume input for $z=\chi w$ is exactly
$$
 f=-\chi v\cdot\nabla w-\nu(2\nabla\chi\cdot\nabla w+w\Delta\chi).
$$
This retains the cutoff commutator. The commutator has $H^3$ norm bounded by $C_a$ under (2). For clarity near the edge $a/2$, on a small neighborhood on the shallower side use the analytic bounds since a fixed smaller closed strip around $y=a/2$ lies strictly inside every contour family with $\rho$ bounded below. We will use radii only in $[\rho_0/4,\rho_0)$ and times with $\rho_0-\beta t\ge\rho_0/2$. Equivalently one can cover the edge using interior div-curl with a buffer and the real-strip analytic norm there. We give the precise dependence below.

Let $\Psi$ be the Dirichlet stream function of $v$ and put $V=J\nabla(\chi\Psi)$, $W=\operatorname{curl}V$. In the analytic region $V=v,\ W=z=w$. On $y\ge a/2$ we have $\|W\|_{H^4}\le C_a$ directly by (2) and interior estimates on the cutoff derivatives (Poincaré controls $\Psi$). The analytic transport estimate therefore applies. Also, for the real $H^3$ tail of the convective term one only needs $v$ through $H^3$ locally. The global $L^2$ bound and local $H^2$ curl on a slightly larger band control this. The missing buffer just below $a/2$ costs $C_a\|z\|_{X^1_\rho}$ by interior Cauchy estimates in a fixed smaller complex neighborhood, since $\rho\ge\rho_0/4$. Thus the real tail of $f$ costs at most $C_a(1+\|z\|_{X^1_\rho})$, including the buffer.

The flux input is the same as for $w$ because the fields coincide near the boundary. Up to sign, the $l$th coefficient is the integral of $v\cdot\nabla w$ against $H_l=|x|^{|l|}e^{-il\theta}$ divided by $2\pi$. This follows by differentiating $\int H_l w=0$ (no slip) and integrating the Laplacian twice. Split the integral with $\chi$ and $1-\chi$. For this integral split at real depth $3a/4$ inside the overlap. Up to there the cutoff is one. The real-segment integral is bounded by the normal contour norm by sending the contour parameter down to zero on $0<y<3a/4$ and using Fatou's lemma, first on compact subintervals. For $y\ge3a/4$ the residual weight $\exp((\sigma_\rho-y)|l|)$ is bounded by $\exp(-a|l|/4)$ and the real Sobolev tail suffices. No cutoff is analytically continued. On the near side the exponential in $H_l$ satisfies $(1-y)^{|l|}\le e^{-y|l|}$, so the weighted sum through order $k$ is bounded by $C_a(\|V\cdot\nabla W\|_{X^k_\rho}+1)$ by using the real contour and (2) out to the cutoff. On the far side use
$$
 v\cdot\nabla w=\operatorname{curl}\operatorname{div}(v\otimes v).
$$
Move both derivatives onto $(1-\chi)H_l$. The cost is at most $C_a(1+|l|)^2e^{-2a|l|}\|v\|_2^2$ since the harmonic is a monomial. This proves the required boundary estimate without any far vorticity norm.

### Closing the estimate without assuming analytic continuation

Here are details for using (4) on actual solutions. At fixed positive viscosity use successive *linear* Stokes solves, freezing the quadratic forcing at the preceding velocity and retaining no slip. In the localized equation for an iterate the commutator uses the current iterate, only in the real transition band. All convection and boundary forcing estimates use the preceding iterate. Work on small successive time intervals, extending each iterate by the actual solution on the past, so (4) always starts at zero. The initial guess on a new interval is the left endpoint velocity held constant. The same estimates then hold with 4 and 1 in the two bootstrap bounds enlarged to 5 and 2.

We justify this last fixed-viscosity step explicitly. On the compact stopped time interval the smooth solution is bounded and continuous in the fractional Stokes domain $D(A_S^{7/8})$ and in interior $H^j$ on any compact band for every fixed $j$, including at zero by the compactly supported smooth initial velocity. Only $D(A_S^{7/8})$ and interior regularity are used at zero. No higher wall compatibility at time zero is inferred. The Stokes operator here is positive. In the fractional domain the nonlinearity after Leray projection is locally Lipschitz to $L^2$ by the $H^{7/4}$ embedding and multiplication. The integrable semigroup factor $C(\nu t)^{-7/8}$ gives contraction and uniform closeness to the left value on sufficiently short intervals, uniformly in the left endpoint by compactness for this fixed solution. The iterates also approach the left value uniformly as the interval shrinks in $H^5$ on $A$. Indeed start with interior curl bounded in $H^{3/4}$. On nested slightly smaller compact bands localize the linear curl heat equation, writing convection as divergence of velocity times curl. With curl bounded in $H^s$ and velocity locally in $H^{s+1}$ by div-curl, the product is bounded in $H^s$ for $s\ge3/4$. Cutoff commutators have order at most one on the current curl. The whole-plane heat integral gains a further half derivative of curl with integrable cost $C_{\nu,a}t^{-3/4}$, and the localized initial terms are uniformly smooth. Iterate on finitely many bands, starting on a wider compact band, for both current and preceding iterates. This proves the asserted closeness by strong continuity of heat evolution and interior div-curl. Thus a finite subdivision, allowed to depend on viscosity and the full datum, works. It is only an existence device, and its size never enters (4).


In detail, bound for each iterate the supremum of
$$
 \|z(t)\|_{X^1_\rho}+d(t,\rho)^{1/2}\|z(t)\|_{X^2_\rho},
 \qquad d=\rho_0-\rho-\beta t>0,\quad \rho\ge\rho_0/4 .
$$
If the preceding bound is at most 1, the order-one integrand in (4) is $\le C_a d(s,\rho)^{-1/2}$ and the order-two one is $\le C_a d(s,\rho)^{-3/2}$ by taking $\rho'=\rho+d(s,\rho)/2$. The real commutator is bounded independently of either analytic norm. Integration gives a combined bound $C_a/\beta$, hence at most $1/2$ for fixed large $\beta=\beta(a)$. Start with zero localized vorticity, and take $c_a\le \rho_0/(2\beta)$. Passing to the limit in the smaller open contours uses local normal-family compactness and lower semicontinuity of the contour integrals and Fourier sums (first keep finitely many Fourier modes and compact interior segments on a smaller collar, use normal-family convergence there, then exhaust those segments, enlarge the finite mode set and take the supremum over contours). The limit agrees on the real strip by Stokes convergence. Holding the left value on the next interval respects the bound since $d$ decreases. There is no iteration of constants over the subdivision. This proves the uniform analytic bound. The real contour, interior Cauchy estimates and the velocity bounds above now give (3).

## 4. Closing the stopped interval and choosing viscosity

Let $E=\|v-U\|_2^2$. Testing against the smooth Euler flow and integrating by parts, as in (1.13) of the cited wall paper, gives
$$
 E(t)\le 2\int_0^t\|\nabla U\|_\infty E
 +\nu\int_0^t\|\nabla U\|_2^2
 +2\left|\int_0^t\!\int_{\partial D}\nu w\,U\cdot\tau\right| .
$$
Only the signed integrated trace is required. Test the vorticity equation with $\phi=y\zeta(y/\sqrt\nu)\,U(t,1,\theta)\cdot\tau$, where $\zeta$ is smooth, one near zero and supported in $[0,1)$. Its trace vanishes and its outward derivative at the wall is $-U\cdot\tau$. Green's identity expresses the last integral without the factor 2 as the endpoint change of $\int_D w\phi$ minus the space-time integral of $w(\partial_t+v\cdot\nabla+\nu\Delta)\phi$, up to orientation. Each is bounded by
$$
 C_a\sqrt\nu\big(1+\sup_{s\le t}\|U(s)\|_{H^6}^2\big).
$$
Indeed (3) controls the mass, the tangential speed and $v_r/y$, and the derivatives of the smooth slip are controlled by the Euler equation and the disk pressure estimate. Take $\sqrt\nu<a/5$.

We record quantitative allowances to avoid an unspecified viscosity subsequence. Let $M=2+\sup_{s\le t_*}\|U(s)\|_{H^7}$. The usual two-dimensional Euler logarithmic estimate gives for fixed $a$ and small $r$
$$
 M\le \exp(\exp(C_a r^{-3})).
$$
For details, the initial $H^7$ norm is polynomial in $1/r$ by div-curl and the bump formula. Vorticity maximum is conserved, at most $C_a r^{-2}$. The Dirichlet disk singular integral gives $\|\nabla U\|_\infty\le C(1+\|\Omega\|_\infty)(1+\log(2+\|U\|_{H^7}))$ by the following splitting. Subtract the value at the observation point, treating constant vorticity by solid rotation. Both the direct and reflected differentiated kernels are bounded by $C/|x-z|^2$ since $|1-x\bar z|\ge |x-z|$ in complex notation. Split at $(2+\|U\|_{H^7})^{-1}$ and use the Lipschitz bound inside. Apply the standard smooth Euler energy inequality on the disk. Equivalently differentiate the transported vorticity through order six. The transport has no boundary term and the commutator is bounded in $L^2$ by $C\|\nabla U\|_\infty\|U\|_{H^7}$ by interpolation of the two differentiated velocity factors between $L^\infty$ and $H^6$ for $\nabla U$. Dirichlet elliptic regularity controls $H^7$ by the vorticity $H^6$ norm. Logarithmic Gronwall on $t_*\le1$ gives the displayed allowance.

Consequently $\|v-U\|_2\le C_a e^{C_a M^2}\nu^{1/4}$ on the stopped interval up to $\min(c_a,t_*)$. For small $r$ we have $t_*<c_a$. In the transition region $a/4\le y\le a/3$, (3) and $\Omega=0$ turn this into
$$
 \|w-\Omega\|_{H^6(a/4\le y\le a/3)}
 \le C_a e^{C_a M^2}\nu^{1/8}.
$$
Use a smooth cutoff in $(a/5,2a/5)$, the curl bound in $H^{-1}$ from the velocity difference, and interpolation with the uniform $H^{13}$ bound.

Set $Z=\eta(w-\Omega)$ with $\eta$ zero up to depth $a/4$ and one past $a/3$. The cutoff equation is
$$
 (\partial_t+v\cdot\nabla-\nu\Delta)Z
 =-\eta(v-U)\cdot\nabla\Omega+\nu\eta\Delta\Omega
 +(v\cdot\nabla\eta-\nu\Delta\eta)(w-\Omega)
 -2\nu\nabla\eta\cdot\nabla(w-\Omega).
$$
The viscous source $\nu\eta\Delta\Omega$ costs $C_a\nu M$ in $H^4$. Interior div-curl gives on $y\ge a/4$
$$
 \|v-U\|_{H^5}\le C_a\big(\|Z\|_{H^4}+e^{C_a M^2}\nu^{1/8}\big)
$$
by including the transition buffer in the preceding interpolation. Bootstrap $\|Z\|_{H^4}\le1$. The ordinary differentiated energy estimate (no physical boundary terms since $Z$ vanishes there), the $H^4$ product estimate and the transition bound give
$$
 \frac{d}{dt}\|Z\|_{H^4}
 \le C_a(1+M)^2\|Z\|_{H^4}+C_a e^{C_a M^2}\nu^{1/8}.
$$
For example the transport commutator is bounded by $C\|v\|_{H^5(y\ge a/4)}\|Z\|_{H^4}$, and in the first source use the preceding velocity difference estimate. Work initially with a regularized norm at zero. Thus from zero initial difference the bound is $C_a e^{C_a M^2}\nu^{1/8}$ after increasing $C_a$. For $1/r=\log^{\circ4}(1/\nu)$ this is $o_a(1)$, since $\log(1/\nu)=\exp(\exp(\exp(1/r)))$ dominates $M^2$. This strictly improves both bootstraps, as $\Omega=0$ on $A$. In particular (1) follows at $t_\nu=t_*$ by interior Sobolev embedding. Up to arrival, the same comparison gives an upper bound with the same leading constant on $K$, since the transported cores cannot contribute more than their full disjoint masses and the background on $K$ is constant. Thus (1) also holds for the running supremum up to arrival.

Finally $V_a$ itself has zero boundary value. Comparing the unforced no-slip evolution directly with this steady swirl over the **whole** prescribed interval gives
$$
 \sup_{[0,T]}\|v-V_a\|_2^2\le
 e^{2T\|\nabla V_a\|_\infty}
 \left(\|v(0)-V_a\|_2^2+\nu T\|\nabla V_a\|_2^2\right)=o_{a,T}(1).
$$
Choose $a_j=1/(200j)$ and successive positive thresholds $\nu_j<\nu_{j-1}/2$ sufficiently small that for all $0<\nu\le\nu_j$ at fixed $a_j$ the stated support, time and bootstrap conditions hold, $t_*<T$, the interior $H^4$ error and the last velocity norm are at most $1/j$, and the bump supports start in $y<17a_j$. Also choose $\nu_1$ sufficiently small for $R(\nu)>e$ throughout the range. Each of the finitely many smallness requirements at stage $j$ uses fixed $a_j$, before taking their minimum with the halving threshold. Use $a_j$ on $(\nu_{j+1},\nu_j]$ and zero data above $\nu_1$. Since $V_{a_j}\to Jx$ in energy, this proves the claim, with a single family for all finite $p>1$. No uniform analytic lifespan as $a\downarrow0$ has been used.

