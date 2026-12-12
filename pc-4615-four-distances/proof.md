# A one-radius test for kinetic dissipation with frozen low-mode energy

Denis Titov (DTitovAI) · Research draft for PC‑4615 · 12 December 2026 · Developed with OpenAI Codex

## 1. Precise scope

Work on the cube of side $2\pi$ with normalized volume and zero spatial mean, using the physical gradient (Fourier multiplier $ik$). Consider stationary real incompressible Navier–Stokes velocities driven at $0<|k|\le2.1$, as in [Iyer et al., supplement, Table 2 and large-scale properties](https://arxiv.org/html/2504.13298v1). Only the support of the drive enters. Individual mode work rates may have either sign and depend on the solution. Use classical stationary solutions admitting the mean energy and covariance balances and finite third moments. The same argument applies to a conservative Fourier Galerkin system with the classical nonlinear term projected onto retained modes. For the adaptive radius statement assume also finite mean cubed gradient norm in spatial $L^3$ for each fixed viscosity. No uniform regularity at high Reynolds number is assumed.

Write $\langle\cdot\rangle$ for the statistical and spatial mean, with an additional uniform average over the unit vector $e\in S^2$ in quantities involving increments. Put $\delta u=u(x+he)-u(x)$, $\delta u_L=e\cdot\delta u$, and
$$
 S(h)=\langle(\delta u_L)^2\rangle,\quad A(h)=\langle|\delta u_L|^3\rangle,\quad
 B(h)=\langle(\delta u_L)^3\rangle,\quad T(h)=\langle|\delta u|^2\rangle .
$$
Let $3U^2=\langle|u|^2\rangle>0$, $\varepsilon=\nu\langle|\nabla u|^2\rangle$, $Re=UL/\nu$, $C_\varepsilon=\varepsilon L/U^3$. We use the integral length
$L=\pi\sum_{k\ne0}V_k/|k|\,/(4U^2)$, $V_k=\mathbb E|u_k|^2$, so $0<L\le3\pi/4$. Whenever $L$ denotes another bounded positive length, the estimates below before using this upper bound are unchanged.

**Theorem.** At every single separation $0<h\le1$,
$$
 \boxed{\qquad
 \frac{15\nu S(h)}{h^2}\ \le\ \varepsilon\
 \le\frac{15\nu S(h)/h^2+62 A(h)/h}{1-2h^2/7}.
 \qquad}                                                       \tag{1}
$$
No fitting of an inertial interval, measurement of a derivative, knowledge of the shell inputs or isotropy approximation is required. The numerical constant 62 is conservative. The angle average is essential.

## 2. Exact spherical identities

For each nonzero frequency let $D_k=\nu |k|^2 V_k$, and let $I_k$ be its expected rate of injection into half the squared velocity, so that $\sum I_k=\sum D_k=\varepsilon$. The sums include both signs. For the frozen-mode implementation, $I_k$ is the work needed in the stationary modal balance. A deterministic continuous-time forcing with the stated support suffices. Discrete time-stepping or aliasing errors are not included.

With $x=|k|h$ use spherical Bessel functions $j_0(x)=\sin x/x$, $j_1=-j_0'$ and $j_{m+1}=(2m+1)j_m/x-j_{m-1}$, continued at zero. Define
$$
 \Phi(x)=15j_2(x)/x^2=\tfrac{15}{16}\int_{-1}^1(1-z^2)^2\cos(xz)\,dz .
$$
In particular $\Phi(0)=1$ and $0\le1-\Phi(x)\le x^2/14$. Two integrations by parts give the integral formula, whose normalized second moment is $1/7$. We have
$$
 S(h)=2\sum_k V_k(1/3-j_1(x)/x),\qquad
 T(h)=2\sum_k V_k(1-j_0(x)).
                                                               \tag{2}
$$
Indeed each Fourier vector is perpendicular to $k$. At fixed $z=e\cdot k/|k|$ the azimuthal average of its squared longitudinal component is $(1-z^2)|u_k|^2/2$. Apply Parseval and integrate $z$ with density $1/2$.

The exact stationary longitudinal relation is
$$
 G(h):=-5 B(h)/(4h)=\sum_k(I_k-D_k)\Phi(|k|h),\qquad
 Y(h):=G(h)+\frac{15\nu}{2h^2}(T(h)-3S(h))=\sum_k I_k\Phi(|k|h).
                                                               \tag{3}
$$
Here are details for general periodic statistics. Let $F(h)=\langle\delta u_L|\delta u|^2\rangle$. The trace covariance balance gives
$\operatorname{div}_z\langle\delta_z u|\delta_z u|^2\rangle_{x,\mathrm{stat}}=4\sum_k(D_k-I_k)\cos(k\cdot z)$.
The nonlinear contribution to the covariance equation is minus the divergence of $\langle\delta_z u\,u(x)\cdot u(x+z)\rangle$ and the single-point squares give zero divergence by incompressibility. Pressure drops out by integration by parts. For a Galerkin projection the projector moves onto the retained translated field. Integration over the ball, or its periodic lift if needed, yields $F(h)=4h\sum(D_k-I_k)j_1(x)/x$.

For completeness, isotropize the correlation tensor by jointly rotating its argument and indices, including reflections. This is an angular calculation on the periodically extended field. It does not impose rotation invariance on the lattice. Write
$$
 \langle u_i(x)u_j(x)u_k(x+he)\rangle_{\rm iso}
 =a e_i e_j e_k+b(e_i\delta_{jk}+e_j\delta_{ik})+d e_k\delta_{ij}.
$$
Its divergence in the third index is zero, so $a'+2a/h+2b'-2b/h=0$ and $d'+2d/h+2b/h=0$. The trace in the first two indices is a bounded radial divergence-free vector, hence $a+2b+3d=0$. Thus $B=6(a+2b+d)=-12d$ and $F=B+4(2b+d)$ by expanding the increments, giving $F=(h^4B)'/(3h^3)$. Integrate and use $(x^3 j_2)'=x^3 j_1$ to obtain the first part of (3). Formula (2) and $j_2=3j_1/x-j_0$ give the second. These are conventional spectral and kinematic identities. The use below of signed, unknown shell work and a single longitudinal radius is the relevant step here.

## 3. Control of the force correction by the same measured increment

The following elementary inequalities hold for $0<h\le1$ for each individual velocity realization, with spatial and angular averaging only. Put $V=\sum |u_k|^2$ and denote the instantaneous second moment by $S_u$:
$$
 \frac{h^2}{16} V\le S_u(h)\le\frac{h^2}{15}\|\nabla u\|_2^2,\qquad
 S_u(h)\le T_u(h)\le5S_u(h).                                  \tag{4}
$$
The upper gradient inequality follows from $1-\cos t\le t^2/2$ in the angular integral. For $x\le1$, Taylor's lower bound gives $2(1/3-j_1(x)/x)\ge x^2/15-x^4/420\ge x^2/16$. For $x\ge1$ the same multiplier is at least $1/16$. On $[1,4]$ it increases since $(j_1(x)/x)'=-j_2(x)/x<0$, and for $x\ge4$ use $|j_1(x)/x|\le(1+x)/x^3$. The trace estimate reduces to $2/3+j_0(x)-5j_1(x)/x\ge0$. This function starts at zero and its derivative is $j_3(x)$, positive through $2\pi$. Beyond $2\pi$ use $2/3-1/x-5(1+x)/x^3>0$.

To see the signs used here, $(x^{m+1}j_m(x))'=x^{m+1}j_{m-1}(x)$. On $(0,2\pi]$ the function $j_0$ changes sign once. Successively $j_1$ and $j_2$ start positive and each crosses once since both are negative at $2\pi$. In fact $j_2(\sqrt3\pi)>0$ by $5\pi/3<\sqrt3\pi<7\pi/4$ and the expression $x^3j_2=(3-x^2)\sin x-3x\cos x$ there. Finally $j_3(2\pi)>0$ from the recurrence, proving its positivity throughout.

Write $N_k$ for instantaneous nonlinear work into mode $k$, and $S_f=\{k:0<|k|\le2.1\}$. Project the nonlinear Fourier coefficient onto the plane perpendicular to $k$. Its norm is bounded by
$$
 |k|\int|u\cdot\widehat k|\,|u-(u\cdot\widehat k)\widehat k|\,dm\le |k|V/2
$$
by the pointwise product inequality, where $dm$ denotes normalized volume. Thus $|N_k|\le |k||u_k|V/2$. Stationarity gives $I_k=D_k-\mathbb E N_k$ on $S_f$. The numbers of modes at squared radii $1,2,3,4$ are $6,12,8,6$, so $\sum_{S_f}|k|^6=702$. Therefore
$$
 \begin{split}
 \left|\sum I_k(1-\Phi(|k|h))\right|
 &\le (2h^2/7)\varepsilon+
  \frac{\sqrt{702}\,h^2}{28}\,\mathbb E V^{3/2}\\
 &\le(2h^2/7)\varepsilon+
  \frac{64\sqrt{702}}{28}\,A(h)/h.                              \tag{5}
 \end{split}
$$
Use Cauchy–Schwarz for the finite weighted sum and (4) with $S_u^{3/2}\le\langle|\delta u_L|^3\rangle_{x,e}$. This avoids any Reynolds-independent bound on the third velocity moment. The same calculation allows injection of either sign in each forced mode.

Now $\varepsilon=Y(h)+\sum I_k(1-\Phi)$, $|G(h)|\le5A(h)/(4h)$ and $|T-3S|\le2S$. Since $5/4+64\sqrt{702}/28<62$, this proves (1). The lower inequality is already in (4).

## 4. A test for a whole sequence and its rate

Define $q(h)=hA(h)/(\nu S(h))$. For any prescribed $q_*>0$ choose the first crossing of $q_*$ on $(0,1]$, taking $h=1$ if there is no crossing. Indeed $S(h)>0$, the two functions are continuous and $q(h)\to0$ as $h\downarrow0$ at fixed viscosity by (4) and the gradient moment assumption. Since $q(h)\ge h\sqrt{S(h)}/\nu\ge\sqrt{3}\,h^2 U/(4\nu)$, a crossing exists for sufficiently large $Re$ and $h^2\le 4q_*\nu/(\sqrt3 U)$. Locating that radius may require several trial measurements. Evaluating the bound needs the two longitudinal moments there.

Set $Z(h)=15(L/h)^2 S(h)/U^2$. Then
$$
 Z(h)\le Re\, C_\varepsilon\le
 \frac{1+62q_*/15}{1-2h^2/7}\, Z(h).                          \tag{6}
$$
For fixed $q_*$, $C_\varepsilon\to0$ exactly when $Z/Re\to0$. A positive lower limit is equivalent to a positive lower limit of $Z/Re$, and decay slower than $1/Re$ in the sense $Re\,C_\varepsilon\to\infty$ is equivalent to $Z\to\infty$. For $q_*\downarrow0$ with $Re\to\infty$, the relative error tends to zero, even for rates below a fixed power. One fixed nonzero tolerance alone does not prove existence of a positive limit.

### A single-scale form of the exponent obstruction

At any chosen $h$ put $s=h/L$ and $a=A(h)/U^3$. Then
$$
 C_\varepsilon\le
 \frac{15 Re^{-1}a^{2/3}/s^2+62a/s}{1-2h^2/7}.                \tag{7}
$$
In particular at **only** $s=Re^{-3/(3+\zeta)}$, a bound $a\le C s^\zeta$, $1<\zeta\le3$, implies $C_\varepsilon=O(Re^{-3(\zeta-1)/(3+\zeta)})$. The exponent is the known Onsager-type obstruction. In this forcing setup it suffices to test one moving longitudinal radius instead of postulating a bound over a range of vector increments. If also $S/U^2\ge c s^{2\zeta/3}$ there, the lower bound in (1) matches the power. This last condition cannot be inferred from the upper bound or from a fitted exponent.

For a subpower example choose a positive function $p(Re)$ such that $Re^3 p(Re)\to\infty$ and take $s=(Re^3p(Re))^{-1/4}$. If $a\le C s\,p(Re)$ at that radius, then $C_\varepsilon=O(p(Re))$. If also $S/U^2\ge c(s p(Re))^{2/3}$, then $C_\varepsilon$ has that order from both sides. This applies, for example, to $p=(\log Re)^{-\gamma}$, $\gamma>0$. No such scaling is presumed of the actual turbulent solutions.

See the [independent fixed-radius method](four.md) and [source and scope notes](README.md). The unresolved part is to deduce the large-$Re$ behavior of these observables from the dynamics without a scaling assumption.
