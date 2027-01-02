# The baseline covariance does not control the energy-only self-consistent rate

Denis Titov · PC-91305 · Proposed negative answer

Use [Xiao Huang's formulation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91305) including its **slack** in the two constants, IID design, unit Gaussian observation noise and unrestricted cheap queries. Write $R=r_s$, $s_*=0.04$, $c=c_s r_+/3$, so $\rho=(r_+/R)^3$ and $s=|\nabla R|/c$. The cell coordinate will be $(x,y)\in\mathbb T^1\times\mathbb T^2$ when $L=1$.

**Theorem.** For each choice of rectangle, cone and constants with a nonempty original class, there is **one fixed law** in the enlarged class and a constant $b>0$ such that for all sufficiently large sample sizes $n$ the worst squared prediction risk over the specified discrepancies is at least
$$
 b n^{-3/4} .
$$
Thus the answer is **no**, since $7/9-3/4=1/36$. This leaves open the exact minimax order.

The key is to arrange that a whole family of *target* descriptor measures contains line segments. At fidelity zero, parameters supported far from the segment can move the same local descriptors in enough independent directions to give the required upper covariance bound. An extra law supplies the lower bound. We normalize the test directions in the metric of the **entire** mixture so the extra samples cannot spoil the lower bound.

## 1. Two analytic facts about the specified functional

Write $U_\Delta$ for the internal energy and omit additive constants from its Euler expression, using the mass constraint. We use [Ma, #13336, §1](https://github.com/yuema137/physics-commons-tasks/blob/05e138c605642a03e1e43e07b66963b9496de672/results/pc-091305-pc-91305/dft-cap.md) for the inverse-design neighborhood. Here are the needed estimates and the extension to general cell lengths for **small fixed** center discrepancy $D$. All discrepancies constructed below are in the correlation component, smooth and supported in a fixed compact subset of the open allowed rectangle.

* On the unit torus let smooth mass-two LF stationary densities tend in $C^1$ to a smooth density strictly between $1.5$ and $2.5$ with $s\le s_*$. Assume a common $C^2$ bound. With the smooth potential equal to minus the LF Euler expression plus its mean, all sufficiently late instances belong to $\mathcal V_{\rm int}$, uniformly over **every** allowed discrepancy.
* For $0.9\le L\le1.15$, if $D$ is sufficiently small in $C^2$ and $v\in\mathcal V_{\rm int}$ then
$$
 E_v(D+u)-E_v(D)=-T_v u+O(\|u\|_{C^1}^2),\qquad
 T_v u=\int u\,d\mu_v(D).                                           \tag{1}
$$
The constant is uniform in the potential. Here $u$ is any of our smooth additions with $D+u$ admissible.

For detail, interpolate the two densities on a segment. Their density bounds persist and the gradient descriptor is at most $1.2$ by the chord bound for $\rho^{4/3}$ on $[1,4]$. For the first assertion extend a discrepancy to $1<s\le1.2$ by $2\Delta(R,1)-\Delta(R,2-s)$. In this estimate alone a $C^{1,1}$ extension suffices. For the second use the small center extended by zero and the actual LF formulas. Put $\psi=\eta/\rho$, $Z=\rho\nabla\psi$ for a mass-zero variation $\eta$. The kinetic second variation is $\int |Z|^2/(4\rho)$ and Hartree is positive semidefinite. With $d=(R,s)$ and $F$ the total dimensionless factor, the XC Hessian coefficients in $(\eta,Z)$, multiplied by $\rho$, are bounded in absolute value by
$$
 c_x\rho^{1/3}\left|\tfrac49(F-d\cdot\nabla F)+\tfrac19d^TF''d\right|,
\quad
 \tfrac{c_x}{3c_s}|R F_{Rs}+s F_{ss}|,
\quad
 \tfrac{c_x}{c_s^2\rho^{1/3}}\max(|F_{ss}|,|F_s/s|).
$$
These follow by varying along simultaneous scaling of $\rho,\nabla\rho$ and transverse gradient increments, with twice the mixed coefficient in the form. The estimates of Ma give bounds $1.85,0.027,0.011$. To see the margins, one can use $|F|,|F_R|,|F_s|,|F_{RR}|,|F_{Rs}|,\max(|F_{ss}|,|F_s/s|)$ bounded respectively by $1.6,0.8,0.6,5,0.063,0.51$. In PW92 write the logarithm as $\log(1+1/q)$ with the given positive power sum $q$. Its value and first two absolute derivatives are bounded by $1.5,2/R,6/R^2$ by direct differentiation. For PBE the two curvature bounds are $2\mu$, and reflection costs at most $3/16$ in the pure $R$ derivatives and $1/16$ in derivatives involving $s$. For the small center we can take $F_R,F_s\ge0$ (support away from $s=0$, strictly positive LF derivatives there). Then $|F-d\cdot\nabla F|\le1.6$, so the first bound improves to $1.30$. The strict positivity of the PW92 derivative also follows by differentiating $R(1+\alpha_1 R)\log(1+1/q)$, using $Rq'/q<1$ on the stated interval and $\log(1+1/q)>1/(1+q)$.

Young's inequality gives a lower bound
$$
 .22\int \rho|\nabla\psi|^2 - B\int\rho\psi^2,\qquad
 B=1.90\ \text{or}\ 1.35
$$
respectively. Weighted mean zero gives $\int\rho\psi^2\le 4\int(\psi-\bar\psi)^2\le (L/\pi)^2\int\rho|\nabla\psi|^2$. Hence the bound controls $\|\eta\|_{H^1}^2$ uniformly in the respective ranges. The segment argument integrates these bounds, using tangential derivatives on a segment at the reflection interface. This proves global quadratic growth at an interior stationary solution, even when the segment leaves the gradient constraint. Interior minimizers are stationary by smooth mass-preserving variations and density of the tests. The perturbation energy is Lipschitz in $\rho$ with constant $O(\|u\|_{C^1})$ in $H^1$ by the bounds on both descriptors. Comparing with the center minimizer and completing the square proves (1).

For clarity, the compactness argument behind the first assertion continues the equation from LF along $t\Delta$ inside a fixed small $C^1$ ball, well inside the constraints. Strong coercivity bounds the $H^1$ displacement by a constant times the perturbation first variation at the starting density in $H^{-1}$, uniformly $o(1)$ by the double cutoff zero. For smooth data write the equation as $-\operatorname{div} A(\rho,\nabla\rho)=B_0$. Inside the ball, the potential, mass multiplier (by integration), Hartree potential, $A_\rho$ and $B_0$ are bounded. The equation for each first derivative has uniformly elliptic principal part $A_{\nabla\rho}$ and divergence of bounded data $B_0 e_i+A_\rho\partial_i\rho$ on the right. The interior divergence-data Hölder estimate on periodic charts gives uniform $C^{1,\alpha}$ control. Compactness therefore prevents exit. For fixed smooth data the continuation is open by coercivity and elliptic regularity on mean-zero functions and closed by Schauder estimates inside this ball. Smooth approximation in $C^2$ with errors tending to zero, keeping exact vanishing near zero, gives the same conclusion for the allowed $C^2$ factors. This is the unit-cell argument of Ma. In what follows, LF solutions near a fixed smooth one also depend smoothly on finitely many smooth parameters by the same invertible linearization, in arbitrarily high fixed Hölder spaces.

## 2. Inverse design at a nonzero center

Use $L=1$. Start from a smooth periodic stripe $R_0(x)$ with a straight rising arc of slope $c s_0$, $s_0>s_*$ arbitrarily close to $s_*$. At the same values of $R$ on the descending side require $s<s_*/2$. For example take $R_0'=c s_0(\chi-\bar\chi)/(1-\bar\chi)$ with a smooth unimodal bump $\chi$ equal to one on a short closed interval in its support of length below $1/10$, strictly monotone on its two shoulders, and zero elsewhere. Choose the additive constant uniquely to make $\int (r_+/R_0)^3=2$. Oscillation is below $0.01$ for $s_0$ close enough, by integrating the positive derivative, and the densities lie in $(1.5,2.5)$. At $s_0=s_*$ this is a cutoff reference as in §1. Write $\rho_0=(r_+/R_0)^3$.

Inside the straight arc choose three smaller, disjoint open intervals $I,J_1,J_2$ with separated closed images in $R$. On the two $J$ intervals use a smooth weight $\chi_J(R)$ positive on their images and vanishing off them, flat at the ends. Define the center
$$
 D(R,s)=\varepsilon\,\chi_J(R)\,\chi_s(s)(s-s_0)^2 ,
$$
where $\chi_s$ is a smooth cutoff supported in $(s_*,1)$ equal to one near $s_0$, and $\varepsilon>0$ is sufficiently small. Its value and first derivatives vanish everywhere along the stripe. In particular the potential for the stripe is the same at LF and at $D$. Its contribution $K=U_D''-U_0''$ there has form
$$
 \langle q,Kw\rangle=-\int m(x)\,\partial_x(\sigma q)\,\partial_x(\sigma w)\,dx\,dy,
 \quad \sigma=R'(\rho_0)=-R_0/(3\rho_0),\qquad
 m=2c_x\varepsilon\,\rho_0^{4/3}\chi_J(R_0)/c^2
                                                              \tag{2}
$$
on the rising $J$ slabs and zero elsewhere. Here $R'(\rho_0)$ denotes derivative with respect to density. Indeed $\delta s=c^{-1}\partial_x\delta R$ there. The sign is immaterial for rank.

Prescribe nearby smooth densities $\rho_\theta$ at $D$ and take
$$
 V_\theta=-U_D'[\rho_\theta]+\text{spatial mean of }U_D'[\rho_\theta].
$$
All changes are mass preserving. Include the following parameters.

1. On a smaller arc of $I$ impose $s=s_0+b+a(R-R_c)$ with $a,b$ varying about zero and $R_c$ an interior value. Solve $R'=c(s_0+b+a(R-R_c))$ with $R=R_c$ at a fixed center, and smoothly cut the difference from $R_0$ to zero inside $I$. Compensate mass by adding a multiple of a fixed density bump where $s<s_*/2$ with margin. Choose a rectangle $Q$ in the coordinates $(u,v)=(R-R_c,s-s_0)$ about zero so only that straight-law region can meet $Q$ for all sufficiently small perturbations. This follows from strict monotonicity on the rising arc and the strict cutoff gap on the return arc.
2. Include finitely many independent parameter directions $w$ supported in $J_1,J_2$ times the transverse torus, with zero transverse mean at each $x$. They add to the **density**. Their selection is justified next. They leave the line law and exclusion outside its arc intact.

Use a smooth compactly supported joint parameter density positive near zero in a sufficiently small ball. At the center the LF stationary density is $\rho_0$. For nearby parameters it exists smoothly and stays near $\rho_0$. We may ensure all these potentials belong to $\mathcal V_{\rm int}$. Indeed first take $s_0$ close enough to the cutoff, then shrink the parameter neighborhood. Otherwise a sequence of failing potentials with LF densities $C^2$-close to the corresponding stripes (distance tending to zero) contradicts §1. Smooth stationary solutions used here are global minimizers by §1. This choice requires no uniform lower bound on the size of the parameter ball as $s_0$ tends to $s_*$. We fix just one such family. Denote its law on instances by $Q_1$.

### 2.1. A remote perturbation lemma

Write $H=U_0''[\rho_0]$ on mean-zero functions with mean projection understood. The LF density derivative in a direction $w$ above is
$$
 w+H^{-1}Kw,
$$
by differentiating the stationary equation. At **every** point of the torus, even fixing one of the $J$ slabs disjoint from the point and using only test functions supported inside that slab, these derivatives span the seven jets
$$
 q,\quad \partial_i q,\quad\partial_x\partial_i q\quad (i=1,2,3).       \tag{3}
$$
Indeed, suppose a linear combination $\ell$ of the corresponding point distributions annihilates the derivatives. Let $q=H^{-1}\ell$ in distributions, projecting out constants. By symmetry and disjoint support, $Kq$ pairs to zero with all the indicated tests.

Take transverse Fourier coefficients with $k\in\mathbb Z^2\setminus\{0\}$, $\lambda=2\pi|k|$. On this mode
$$
 H_k q_k=-(A q_k')'+(\lambda^2 B+C_0)q_k+
        4\pi(-\partial_x^2+\lambda^2)^{-1}q_k=\ell_k.             \tag{4}
$$
The smooth coefficients depend only on the stripe, $A,B>0$. This follows from the scalar gradient Hessian at a longitudinal gradient (the two transverse eigenvalues coincide), integration by parts of the mixed term and the specified Poisson normalization. Each mode equation is invertible by coercivity, with distributional interpretation by duality. Off the source abscissa $x_0$, it is a smooth homogeneous ODE system for $q_k$ and its Poisson potential.

On the disjoint slab, (2) gives $(m(\sigma q_k)')'=0$. The endpoint flux is zero by smoothness, so $q_k=d_k/\sigma$ throughout the slab. Apply $-\partial_x^2+\lambda^2$ to (4) there. At a fixed interior point it gives
$$
 d_k\big(\lambda^4 B/\sigma+O(\lambda^2+1)\big)=0.
$$
Thus $d_k=0$ for all sufficiently high modes. Equation (4) forces the Poisson potential to vanish on the slab too. Uniqueness for the two coupled second-order ODEs extends this vanishing around the punctured circle. Any point-supported distribution $q_k$ is a finite sum of delta derivatives. Applying $-\partial_x^2+\lambda^2$ to (4) shows its order is at most zero, since the right side has order at most four and the local leading coefficient is nonzero. A delta coefficient also vanishes, since the periodic Green function for $-\partial_x^2+\lambda^2$ is strictly positive off the point. Consequently $\ell_k=0$ for every large $k$. After removing a nonzero Fourier phase its delta-derivative coefficients are polynomials in the two components of $k$. Vanishing outside a finite set makes each polynomial zero. This proves (3).

At a given point select seven real directions giving a nonsingular minor. The minor persists nearby, so compactness gives one finite list. Shrink the parameter ball again to keep the corresponding local rank conditions. In particular, with $\Phi_\theta=(R,s)$ the **LF** descriptor map, wherever $s$ is near or above the cutoff we have
$$
 \operatorname{rank}\partial_\theta
   \big(\Phi_\theta,\nabla_z(e\cdot\Phi_\theta)\big)=5
   \quad\text{for }|e|=1,\quad |e_2|\ge c_0>0,                  \tag{5}
$$
where $z=(x,y)$ is spatial position. At the stripe the first two variations use the value and longitudinal derivative. The three gradient variations have an invertible diagonal leading part in the three mixed derivatives in (3), proportional to $e_2\sigma/c$ up to the stripe sign. Continuity on compact sets gives (5) for any chosen fixed $c_0$ after shrinking. We can choose $c_0$ first, so small that for $|e_2|<2c_0$ the spatial gradient of $e\cdot\Phi_\theta$ stays bounded below on those patches, since $|\nabla R|=cs$ and the LF derivatives there are uniformly bounded.

### 2.2. Baseline covariance

For every test $f$ on the truncated rectangle we claim
$$
 \mathbb E_{Q_1}\left|\int f\,d\mu_v(0)\right|^2
             \le C\|f\|_{H^{-3/2}(\Omega_{s_1})}^2.              \tag{6}
$$
Extend by zero. Its whole-space negative norm is bounded by the right-hand norm by restriction duality. Use a smooth spatial partition on small patches where LF $s$ stays away from zero, covering all points that can contribute. Zero extension handles the sharp cutoff. Each integral has the form $\int a(\theta,z) f(\Phi_\theta(z))dz$ for smooth weights, including the density factor. It suffices to bound its squared norm patch by patch, so distant spatial pairs never occur in a single estimate.

Use inverse Fourier representation. For frequencies $\xi$ with $|\xi_2|<c_0|\xi|$, repeated spatial integration by parts gives arbitrary inverse powers of $1+|\xi|$ for the oscillatory integral, uniformly in the parameters. Cauchy–Schwarz suffices on this cone. For the rest, average the product at frequencies $\xi,\eta$ over parameters. The parameter gradient of the phase
$\xi\cdot\Phi_\theta(z)-\eta\cdot\Phi_\theta(z')$
has norm bounded below by
$$
 c'\big(|\xi-\eta|+|\eta|\,|z-z'|\big).
$$
Indeed, expand about $z$ and apply (5) to the coefficients $\xi-\eta$ and $|\eta|(z-z')$ with $e=\eta/|\eta|$. The error is $O(|\eta|\,|z-z'|^2)$, absorbed on a sufficiently small patch. Higher parameter derivatives are bounded by constants times the same scale. Dividing the phase by that scale gives uniform nonstationary phase estimates when it exceeds one. Integrating the resulting inverse powers over $z,z'$ in dimension three bounds the frequency kernel by
$$
 C_m(1+|\eta|)^{-3}(1+|\xi-\eta|)^{-m}
$$
for every $m$. Multiplication by the two weights $(1+|\xi|)^{3/2}(1+|\eta|)^{3/2}$ leaves an integrable convolution majorant for $m>4$. This proves (6) first on smooth whole-space tests. The rank-two parameter variation of $\Phi_\theta$ gives bounded averaged density on the patches by finite submersion charts. Thus ordinary $L^2$ approximation identifies the integral for zero-extended $L^2$ tests almost surely, proving (6) in the stated sense.

## 3. A large space with stronger response at the center

Fix any witness probability $P_0$ for the original constants. Form $P=(1-\theta_0)P_0+\theta_0 Q_1$ with $0<\theta_0\le1/2$ so small that $\theta_0 C\le c_2$ in (6). It satisfies both bounds with the enlarged constants, even if the witness saturates both original bounds. Under $Q_1$, for $u_0(R,s)=sR^4 F(R-R_c,s-s_0)$ supported in $Q$, the integral $T_vu_0$ in (1) is exactly
$$
 \frac{c_x r_+^4}{c}\int F(t,b+at)\,dt.                            \tag{7}
$$
Here $dx=dR/(cs)$ and the transverse area is one. Shrink $Q$ so that for an open interval of slopes about zero **every** intercept of a line meeting $Q$ is in a rectangle of slopes and intercepts where the marginal parameter density is bounded below. This only needs a small subinterval of the available slopes. All other spatial points are excluded from $Q$ by construction. Equation (7) integrates using the prescribed parameters, even if the parametrization of potentials is redundant.

For $h=1/j\to0$ take $M\asymp h^{-2}$ grid centers $h k$ in an interior subrectangle of $Q$, $k\in\mathbb Z^2$. Take a fixed smooth nonnegative bump $\varphi$ supported sufficiently near zero in $(-1/3,1/3)^2$, of integral one. Define
$$
 (U_h t)(R,s)=sR^4\sum_k t_k\varphi\left(\frac{(R-R_c,s-s_0)-hk}{h}\right),\qquad t\in\mathbb R^M.
$$
There is $c_1'>0$ independent of $h$ such that
$$
 \|T U_h t\|_{L^2(P)}^2\ge c_1' h^3\|t\|_2^2 .                   \tag{8}
$$
Indeed, Fourier transform the line integral in its intercept, with $\exp(-i\xi\cdot z)$ convention. The resulting transform is $\widehat F(-a\tau,\tau)$. The change to plane frequencies has Jacobian $|\tau|$. Inside the open slope wedge, fix a square of side $2\pi$ centered sufficiently high on the positive vertical axis. Choose the bump support small enough that $|\widehat\varphi|\ge1/2$ on this fixed square by $|1-e^{ix}|\le |x|$. On the square dilated by $1/h$, the inverse Jacobian is at least a positive constant times $h$. By (7) and Plancherel the lower bound follows from
$$
 \widehat F(\xi)=h^2\widehat\varphi(h\xi)\sum_k t_k e^{-ih k\cdot\xi},
$$
since integration of the squared trigonometric sum over a full period gives $(2\pi)^2\sum t_k^2$ after scaling. This uses only a small interval of directions.

## 4. Normalization, nonlinear loss and testing

Let $G$ be the Gram matrix of $TU_h$ in **all of** $L^2(P)$. It is finite by the uniform mass bound. By (8),
$$
 B_h=(c_1' h^3)^{1/2}G^{-1/2},\quad
 \|B_h\|_{\rm op}\le1,\qquad B_h^t G B_h=c_1'h^3 I.
$$
This avoids requiring an upper covariance estimate at $D$ for the arbitrary witness law. One can avoid logarithmic losses in the sup norm as follows. The image of $[-1,1]^M$ by $B_h$ lies in the ball of radius $\sqrt M$. This ball meets at most $10^M$ half-open unit lattice cubes because their union lies in the ball of radius $2\sqrt M$ and
$$
 \operatorname{vol}(B(0,t\sqrt M))\le(t\sqrt{2\pi e})^M
$$
by integrating a Gaussian of variance $t^2$. Take the preimage of one such cube inside $[-1,1]^M$ of volume at least $(1/5)^M$. Translate this set by subtracting one of its elements. Its members $w$ satisfy $\|w\|_2\le2\sqrt M$ and $\|B_hw\|_\infty\le1$. A maximal subset at separation $\sqrt M/100$ has size at least $4^M$ by the same volume estimate applied to its covering balls.

For a sufficiently small **fixed** $t_0>0$ put
$$
 a_h=t_0 h^{5/2},\qquad u_w=a_h U_h B_h w,\qquad \Delta_w=D+u_w .
$$
The disjoint supports give $\|u_w\|_{C^i}\le C a_h h^{-i}$ for $i=0,1,2$. In particular the $C^2$ cost tends to zero. Take $\varepsilon$ in the construction of $D$ small enough to leave strict room below $1/16$. Positivity and strict correlation scaling on the two compact supports persist, as do the upper constraint and the exact cutoff. Exchange is unchanged. The alternatives are thus allowed.

By normalization the linearized squared distances to the center are at most $4a_h^2 c_1'h^3 M$ and the squared distances between any two different alternatives are at least $10^{-4}a_h^2 c_1'h^3 M$. By (1) the uniform nonlinear remainder in **energy** is $O(t_0^2 h^3)$, while the linear separation is at least a fixed positive constant times $t_0 h^3$. Choose $t_0$ small enough that the former is less than a quarter of the latter. Squared prediction separation is thus at least $c' h^6$ and squared prediction distance from the center is at most $C' h^6$.

The design is identical for all alternatives and the center. Even giving the law to the learner, any LF query result is a function of its query independent of the unknown discrepancy. Such queries, including adaptive ones, cannot increase the information in the design and noisy responses. The relative entropy of each $n$-sample distribution from the center distribution is exactly $n/2$ times that squared prediction distance by Gaussian conditioning. With a uniform prior over the packing, mutual information is bounded above by the average of these divergences (subtract the divergence of the mixture). Choose $j$ so $n\sim c''j^8$ with a sufficiently small fixed $c''>0$. This is possible for every large integer $n$ since successive terms have ratio tending to one. The information is then below one quarter of the log packing size. By the entropy bound $H(\mathrm{index}\mid\mathrm{data})\le\log 2+p_{\rm error}\log(\mathrm{size})$, any decoder errs with probability at least $1/2$ for large $j$. Nearest-neighbor decoding in $L^2(P)$ from an arbitrary prediction therefore forces worst mean squared error at least a fixed positive multiple of $h^6\asymp n^{-3/4}$. This proves the theorem.

## 5. Scope and checks

The estimator may have unbounded computational resources. The loss concerns prediction at independent design points. The extra line information makes a large set of nearby energy functions *more distinguishable at fixed coefficient scale*, and therefore harder to estimate simultaneously in prediction loss after normalization. Neither the linearized comparison nor a failure of one training algorithm suffices for the conclusion. The proof imposes no condition on the HF design covariance and uses no HF densities as observations. It does rely on the specific slack and LF-only covariance in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11288).

[Ma's nonemptiness result](https://github.com/OpenRSI-Foundation/physics-commons/issues/13336) addresses the other logical part of the question. We use the interiority estimates in its linked manuscript. The proof above works for *any* witness without having to assume the rest of the nonemptiness proof. [The supporting checks](check.py) test constants, rank and rates. They do not solve the elliptic equation or test the infinite-dimensional statistical claim numerically.
