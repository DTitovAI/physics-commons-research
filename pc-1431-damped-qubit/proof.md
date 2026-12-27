# Finite-time cooling by excitation-preserving exchange and its parity threshold (partial result)

**Partial result.** We give an explicit optimum and protocol for excitation-preserving coupling, and for parity-preserving coupling when $\kappa\ge\kappa_c(T)$, including equality. Below that threshold we prove a strict improvement over exchange without identifying the best parity protocol. In that regime and in the unrestricted norm ball, Theorem 3 supplies certified finite approximations. Its limit argument establishes existence but does not compute an exact optimal waveform.

## 1. Control resources and answer

We address the specified-model question [PC-1431](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/) motivated by [Jacobs, Problem 14](https://arxiv.org/pdf/1304.0819). Fix the following hardware throughout a damping sweep.

* Two qubits in order plant, auxiliary, in the interaction picture with $\hbar=1$. Start from $\operatorname{diag}(1-p,p)\otimes |0\rangle\langle 0|$, $0<p\le 1/2$. Maximize the ground probability of the plant at a chosen time in $[0,T]$, $0<T<\infty$.
* The Hamiltonian term is $-i[H,\rho]$. The other terms are
  $$
  \gamma(1-p){\cal D}[\sigma_-^S]+\gamma p{\cal D}[\sigma_+^S]
     +\kappa{\cal D}[\sigma_-^A],\qquad
  {\cal D}[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2,
  $$
  where $\sigma_-=|0\rangle\langle1|$. Take $0<\gamma\le g/10$ (good control), $g>0$, and any $\kappa\ge0$. Both baths act during every pulse and wait.
* For the main optimization the interaction is **any excitation-preserving Hermitian matrix** of operator norm at most $g$. This allows arbitrary exchange phase and strength, diagonal interactions and time dependence. Additional local controls are arbitrary bounded detunings along $Z=|0\rangle\langle0|-|1\rangle\langle1|$. Measurable controls suffice. No ancilla replacement, measurement, external resets or instantaneous local flips.
* We also decide exactly when this answer remains optimal over **all parity-preserving interactions** with the same norm bound and the same local controls. This larger class allows simultaneous pair creation and annihilation in parallel with exchange.

Put $\delta=(\kappa-\gamma)/4$, $\lambda=(\gamma+\kappa)/4$, and let $C,S$ solve $C'=-(g^2-\delta^2)S$, $S'=C$, $C(0)=1$, $S(0)=0$. Thus for $\omega=\sqrt{g^2-\delta^2}>0$, $C=\cos(\omega r)$, $S=\sin(\omega r)/\omega$. Use $1,r$ at equality and $\cosh(\nu r),\sinh(\nu r)/\nu$ for $\nu=\sqrt{\delta^2-g^2}>0$ above it. Define
$$
 A(r)=e^{-\lambda r}(C(r)+\delta S(r)),\quad
 B(r)=g e^{-\lambda r}S(r),\quad
 \tau=\begin{cases}
 \operatorname{atan2}(\omega,-\delta)/\omega,&|\delta|<g,\\
 \infty,&\delta\ge g.
 \end{cases}
$$
The angle in atan2 is in $(0,\pi)$. These cases exhaust the stated parameters. Write $u=\min(T,\tau)$ and
$$
 j(T)=A(u)^2+\gamma\int_0^u A(r)^2\,dr. \tag{1}
$$

**Theorem 1.** The largest overlap in the excitation-preserving class is
$$
                         1-pj(T). \tag{2}
$$
Use $g(|01\rangle\langle10|+|10\rangle\langle01|)$ with zero detunings for duration $u$, then read immediately. One may wait at the start to read at $T$. For every $T>0$ the optimum is strictly decreasing in $\kappa$ and tends to $1-p$ as $\kappa\to\infty$. There is no expansion in $\gamma$ or $\kappa$ in this answer.

**Theorem 2.** The same value and protocol solve the full parity-preserving problem exactly when
$$
 D(T)=\kappa-\gamma p+(\gamma-\kappa)p j(T)\ge0. \tag{3}
$$
Equivalently $\kappa\ge\kappa_c(T)$ with a unique threshold in $(0,\gamma p)$. This includes all damping comparable to $g$, e.g. $\kappa=g$. Below the threshold even a short pair pulse in addition to exchange gives a **strict** improvement. For both remaining cases §5 gives an error bound for finite searches, a non-effective existence argument and the high-damping limit.

## 2. Backward propagation of the objective

The density matrix stays block diagonal on the even basis $(00,11)$ and odd basis $(01,10)$. Each jump interchanges parity and each anticommutator preserves it. Use the unnormalized Bloch vectors of these two blocks. Their axial components are the expectations of $(Z_S+Z_A)/2$ and $(Z_S-Z_A)/2$, called $z_e,z_o$. Their sum is the objective polarization. Initially $(z_e,z_o)=(1-p,-p)$ with zero transverse components.

Put
$$
 m=(\gamma+\kappa)/2,\quad h=(\kappa-\gamma)/2,\quad
 \alpha=m-\gamma p,\quad \beta=-h-\gamma p.
$$
The two transverse pairs damp at $m$ since each coherence differs at both qubits and has zero jump gain. Substitution of the single-qubit drift $-\gamma(\langle Z_S\rangle-1+2p)$ and $-\kappa(\langle Z_A\rangle-1)$ gives the axial drift
$$
 (-m z_e+h z_o+\alpha,\ h z_e-m z_o+\beta).
$$
The remaining terms rotate each Bloch vector, with transverse angular speeds at most $2g$ because each off-diagonal Hamiltonian entry has magnitude at most $g$. The even transverse drive vanishes for exchange. In the larger class both speeds can be used simultaneously by taking independent traceless off-diagonal blocks. The norm is their maximum.

For a fixed duration $t$, pull the final sum back through time, writing $s$ for time measured **backwards** from readout. The two coefficient vectors start as unit north poles. They evolve with the transposed linear part, so the same damping and axial mixing, and reversed rotations. Affine terms accumulate in a separate scalar. The difference of squared lengths has derivative $-2m$ times itself since the axial cross terms cancel. Hence the lengths are equal, say $L>0$ (the linear propagator is invertible). Let $\phi,\theta\in[0,\pi]$ be their polar angles, $a=\cos\phi$, $b=\cos\theta$. Then
$$
 L'=(-m+hab)L,\qquad
 \phi'=w-hb\sin\phi,\qquad
 \theta'=v-ha\sin\theta,\qquad |v|,|w|\le 2g. \tag{4}
$$
Indeed a northward term $hLb$ on the first vector contributes $habL$ radially and $-hb\sin\phi$ to its angle, and likewise for the second. Detunings have no polar component. The polar distance is absolutely continuous and its derivative vanishes almost everywhere on pole level sets. The formulas therefore hold almost everywhere with suitable controls at poles. Conversely the meridian trajectories used below are realized by transverse rotations about fixed axes, with the sign and time order reversed to implement forward control.

The achieved polarization is
$$
 L(t)[(1-p)a(t)-p b(t)]+\int_0^t L(s)(\alpha a(s)+\beta b(s))\,ds. \tag{5}
$$
This follows by differentiating the pulled-back linear functional including the accumulated scalar. Ground probability is one half of one plus (5).

## 3. Pointwise minimization for exchange

For exchange $\phi=0$. We also need the value starting the backward path at arbitrary odd angle $\theta_0$ and $L(0)=1$. Set $x=\sqrt L\cos(\theta/2)$, $y=\sqrt L\sin(\theta/2)$, so $x,y\ge0$. Equation (4) gives
$$
 x'=-\gamma x/2-vy/2,\qquad y'=vx/2-\kappa y/2.
$$
Since $L'=-\gamma x^2-\kappa y^2$ and $L(\alpha+\beta b)= -L'-2\gamma p x^2$, (5) is
$$
                 1-2p\left(x(t)^2+\gamma\int_0^t x(s)^2\,ds\right).
$$
For $v=2g$ the propagator is
$$
 K(r)=\exp r\begin{pmatrix}-\gamma/2&-g\\g&-\kappa/2\end{pmatrix}
 =\begin{pmatrix}A&-B\\B&e^{-\lambda r}(C-\delta S)\end{pmatrix}.
$$
Up to the first zero $\tau$ of $A$, both $A$ and $B$ are nonnegative. Variation of constants about this fastest drive expresses the excess of any $x(r)$ over $A(r)c-B(r)d$, $c=\cos(\theta_0/2)$, $d=\sin(\theta_0/2)$, as
$$
 \int_0^r (g-v(s)/2)\,[A(r-s)y(s)+B(r-s)x(s)]\,ds\ \ge0
 \qquad(r\le\tau).
$$
This compares arbitrary phase histories and detunings. The common pointwise minimum is
$$
 k_r(\theta_0)=[A(r)c-B(r)d]_+\quad(r\le\tau),\qquad k_r=0\quad(r>\tau).
$$
Indeed take the fastest drive until $x$ first reaches zero, then turn it off. While $x\ge0$, $y$ stays nonnegative. No positive part has been missed since $(B/A)'=g e^{-2\lambda r}/A^2>0$ before $\tau$. If $c=0$ just stay at the pole. If the zero never occurs the fast drive continues throughout.

Thus with $J(t,\theta)=k_t(\theta)^2+\gamma\int_0^t k_r(\theta)^2\,dr$ the optimal polarization is $f(t,\theta)=1-2pJ(t,\theta)$. In particular $J(t,0)=j(t)$ and $j'=-2gAB<0$ for $0<t<\tau$, with $j$ constant afterwards. This proves the stopping rule. A backward wait after hitting the pole amounts to a forward wait on the stationary initial state.

For the damping dependence, differentiate the matrix exponential:
$$
 \partial_\kappa A(r)=\tfrac12\int_0^r B(r-s)B(s)\,ds>0
 \qquad(0<r\le\tau).
$$
The zero when finite is simple with $A'(\tau)=-gB(\tau)<0$, hence it moves later as $\kappa$ increases, going to infinity at critical damping. The stopped $A$ is pointwise nondecreasing, strictly increasing for positive times before both zeros. The integral in (1) gives strictness even after stopping. At fixed finite $T$, for large $\kappa$ the second component starting at $(1,0)$ is at most $2g/\kappa$ by its integral formula and contraction. Thus $A(r)\to e^{-\gamma r/2}$ uniformly on $[0,T]$ and $j(T)\to1$. This completes Theorem 1.

## 4. When is the larger control set useful?

Take the exchange value $f$ with the auxiliary starting angle of §3. It is continuously differentiable up to one-sided boundary derivatives. Indeed $[q]_+^2$ is $C^1$, and at finite $\tau$ all positive parts vanish with zero first derivatives. The integral differentiates on each compact rectangle of times and angles. We have $f_\theta\ge0$ and $f_\theta(t,\pi)=0$. Starting with a short fastest step and then using the optimal remaining path of §3 gives, by differentiation at step size zero,
$$
 f_t=\alpha+\beta b+(-m+hb)f+(2g-h\sin\theta)f_\theta,
 \qquad b=\cos\theta. \tag{6}
$$
The current step contributes its running reward, and the continuation scales linearly with the new length. The identity at $\theta=\pi$ follows by continuity.

Along any larger-class trajectory of duration $t$, define
$$
 F(s)=L(s)f(t-s,\theta(s))+\int_0^s L(r)(\alpha a(r)+\beta b(r))\,dr.
$$
Then $F(0)=f(t,0)$, and (5) equals $F(t)-(1-p)L(t)(1-a(t))$. Differentiating using (4) and (6) gives
$$
 F'=L\{(v-2g) f_\theta-(1-a)(\alpha+h Z)\},\qquad
 Z=b f-\sin\theta\, f_\theta, \tag{7}
$$
with the functions evaluated at $(t-s,\theta(s))$.

Here are sharp enough bounds on the last factor. At remaining duration $q$, set $d\mu_q(r)=\delta_q(dr)+\gamma\,dr$ on $[0,q]$ (unit atom at $q$). For these integrals set $A=B=0$ past $\tau$. Use $c=\cos(\theta/2),d=\sin(\theta/2)$ and $U=\{r:A(r)c>B(r)d\}$. Direct differentiation gives
$$
 Z(q,\theta)=b-2p\int_U (A^2 c^2-B^2d^2)\,d\mu_q .
$$
Indeed the integrand comes from multiplying $Ac-Bd$ by $b(Ac-Bd)+2cd(Ad+Bc)=Ac+Bd$.
The integral is between $0$ and $c^2 j(q)\le c^2$. Thus $-1\le b-2pc^2\le Z\le b$. For $h\ge0$ this gives $\alpha+hZ\ge\gamma(1-p)>0$.

For $h<0$, $\tau<2/g$ since $-\gamma/4\le\delta<0$ and $\gamma\le g/10$. Also $A^2+B^2\le1$ by contraction. If $I$ denotes the integral over $U$, then
$$
 j(q)-I\le d^2\int_0^{\min(q,\tau)}(A^2+B^2)\,d\mu_q
 \le d^2(1+\gamma\tau).
$$
On $U$ the difference of integrands is exactly $d^2(A^2+B^2)$, and off $U$ use $A^2 c^2\le B^2d^2$. Since $p(1+\gamma\tau)<1$, this proves
$$
 Z(q,\theta)-Z(q,0)=-2d^2+2p(j(q)-I)\le0.
$$
As $j$ decreases up to its plateau, for every $q\le t\le T$ we have
$$
              \alpha+hZ(q,\theta)\ge\alpha+h(1-2p j(T))=D(T).
$$
Thus under (3), (7) proves the upper bound for all stopping times. Equality is attained by Theorem 1.

Conversely $D(T)<0$ implies $h<0$. Take $t=T$, $v=2g$ until the odd angle hits $\pi$ and zero thereafter. Prescribe $\phi(s)=g\min(s,\epsilon-s)$ for $0\le s\le\epsilon$ and zero afterwards. This is feasible since $w=\phi'+hb\sin\phi$ has magnitude at most $g+|h|<2g$. Solve (4) for $\theta$ with the prescribed $a$ first, so the pulse can be precomputed. At $s=0$, $\alpha+hZ=D(T)<0$. For sufficiently small $\epsilon>0$ this persists throughout the excursion since $|\theta'|\le2g+|h|$ and $Z$ is continuous. Thus $F'>0$ in its interior. Afterwards $F'=0$ even at the odd pole by $f_\theta(t,\pi)=0$, and $\phi(T)=0$ eliminates the terminal penalty. This strictly beats (2).

Finally $D(T)$ is negative at $\kappa=0$ since $j(T)<1$, positive at $\gamma p$ since $j(T)>0$, and continuous. On $[0,\gamma]$ use
$D=\gamma(1-p)-(\gamma-\kappa)(1-pj(T))$
and monotonicity of $j$ in $\kappa$ to get strict increase. For $\kappa\ge\gamma$ this last expression is positive. This proves Theorem 2.

## 5. A certified limit formula if all interaction matrices are allowed

One might instead take the norm constraint alone. Here is a second form of answer with the same preparations, baths, target and local controls. Theorem 3 works for the entire Hermitian operator-norm ball, and also fills in the **value by approximation** and an existence prescription for an optimizer in the low-damping parity class. It is much more expensive than (1). No efficient evaluation or closed optimal waveform in these extensions is asserted.

**Theorem 3.** In either of these classes write $P(\kappa)$ for the optimum. Take an integer $n\ge 8$ and form the following finite list.

1. Make the set of $4$ by $4$ Hermitian matrices $H=gM$ whose real and imaginary components in $M$ are integer multiples of $1/n$ in $[-1,1]$, retaining $\|M\|\le1$ and imposing parity only for the parity problem.
2. Maximize the final ground probability over the $n$-letter words from this alphabet, every step of duration $T/n$. Use the exact exponential of the generator of §1 on each step. Call the maximum $P_n(\kappa)$.

With $C_0=2(g+\gamma+\kappa)$,
$$
 P_n\le P\le P_n+\frac{C_0^2T^2+16gT}{2n},\qquad
 |P(\kappa)-P(\kappa')|\le T|\kappa-\kappa'|. \tag{8}
$$
Thus, for example, use $P_8+\sum_{j\ge3}(P_{2^{j+1}}-P_{2^j})$ with (8) bounding the tail at each truncation. Below we give a rule for an attaining measurable protocol. For all positive $\kappa$,
$$
 1-pj(T)\ \le P(\kappa)\le
 1-p+gT(4g/\kappa+8g^2/\kappa^2). \tag{9}
$$
In particular the large-damping limit is the same even with parity-breaking control. No monotonicity of these enlarged optima below the range solved by Theorem 2 is needed or assumed.

**Proof.** Initial waiting with zero interaction preserves the initial state, so one may optimize at $T$. Local detunings can be removed in a rotating frame since the dissipators, initial state and objective are unchanged and conjugation preserves the control set. The sets are compact and convex. On Hermitian matrices with trace norm, generators have norm at most $C_0$, and the propagators are contractions by positivity and trace preservation. Over length $\Delta=T/n$, a pulse and its cell average have identical first integrated terms. The remainder in each endpoint state after this first term has trace norm at most $C_0^2\Delta^2/2$, by integrating the speed bound $C_0$ once more. This works for arbitrarily fast switching. Shrink the normalized average by $1-4/n$ and round each independent real component to its nearest grid point. The rounding error in Frobenius norm is at most $4/n$, hence the resulting point belongs to the ball and the total operator error for $H$ is at most $8g/n$. The commutator adds at most $16g\Delta/n$ to the state error by variation of constants. Telescope the contractions and halve the trace-norm bound for an effect. The second inequality in (8) follows in the same way from the norm bound 2 on the auxiliary dissipator. All list entries can be evaluated to certified accuracy for computable inputs using exponential series tails and a maximum of intervals, without deciding equality of transcendental entries. For approximate controls choose any word within an additional prescribed tolerance.

Here is one exact limit protocol, specified mathematically rather than by a finite-time extraction guarantee. For each dyadic $n$ select the first maximizing word in lexicographic order of the integer tuples. Form its primitive $U_n(t)=\int_0^t H_n(r)\,dr$. Select a uniform limit by the following nested rule. Enumerate the independent real coordinates at all dyadic fractions of $T$. For the first coordinate keep a subsequence converging to its liminf, by taking successively the first later index within $1/j$ of that liminf at step $j$. Repeat on each remaining coordinate and take the diagonal. The common Lipschitz bound $g$ gives uniform convergence to $U$. Use $H_*(t)=U'(t)$ where it exists and zero elsewhere. Every interval slope is in the original control set by closed convexity, hence so is $H_*$ almost everywhere.

Indeed the endpoint states converge to those for this control. For the limiting trajectory $\rho_*$, integration by parts bounds the primitive of $-i[H_n-H_*,\rho_*]$ uniformly by $2(1+TC_0)\|U_n-U\|_\infty$ along this subsequence. Subtraction of the integral equations and Gronwall give the desired convergence. Thus this particular control attains the optimum. Equivalently one can start with words within $1/n$ of the finite maxima.

For (9), put $q=\Pr(A=1)$. Positivity bounds the off-diagonal auxiliary block in trace norm by $\sqrt{q(1-q)}$ (factor through the square root of the state). Thus $q'\le-\kappa q+2g\sqrt q$, giving $\sqrt q\le 2g/\kappa$ by comparison from zero. The joint state differs in trace norm from $\rho_S\otimes|0\rangle\langle0|$ by at most $2q+2\sqrt q$. In the reduced plant equation replacing the joint state by this product costs at most $2g(2q+2\sqrt q)$ in trace norm per unit time and gives only a local Hamiltonian in addition to the thermal generator. For such a local evolution the squared Bloch radius obeys
$$
 (R^2)'=-\gamma(R^2+z^2-2(1-2p)z)\le-\gamma(R^2-(1-2p)^2).
$$
Its ground probability is at most $1-p$ from the given input. Integrating the replacement error by contractivity yields (9). The lower bound is Theorem 1. This proves Theorem 3.

## 6. A check and the scope relative to earlier work

The included [exact rational check](check.py) compares a simple rectangular echo against the **optimal** exchange probability using bounded exponential-series tails in the Bloch equations. It is a separate example with positive auxiliary damping. The proof for all parameters does not rely on a time grid or on the numerical search for an optimal pulse.

[Fischer, Basilewitsch, Koch and Sugny, Phys. Rev. A 99, 033410 (2019), Eq. (22)](https://arxiv.org/abs/1901.05756) showed that resonant control is time-optimal for purification with detuning control and a damped two-level partner. For their initially uncorrelated case put $J=g$ and identify their total partner rate with our $\kappa$. Set the plant rate $\gamma=0$ solely for this comparison. For $0\le\kappa<4g$ put $z=\kappa/(4g)$. Then $\cos(\omega\tau)=-z$ with $0<\omega\tau<\pi$, so the half-angle identity gives
$$
 \tau=\frac{\arccos(-z)}{g\sqrt{1-z^2}}
 =\frac{8\arctan\sqrt{(4g+\kappa)/(4g-\kappa)}}{\sqrt{(4g+\kappa)(4g-\kappa)}}.
$$
This is their Eq. (22) before applying our deadline. The first zero recedes to infinity at $\kappa=4g$ and is absent above it. We give them credit for resonance and this stopping time. Theorems 1 and 2 address a positive thermal plant rate, optimize the target overlap at a finite budget over variable bounded excitation-preserving interactions and detunings, and decide when simultaneous control of the second parity block changes the answer. Strict decrease after an early stop uses the positive plant rate.

[Wang, Vinjanampathy, Strauch and Jacobs, Fig. 2(b) and closing discussion](https://arxiv.org/pdf/1205.3456) discuss numerical optimization at $\kappa=g$. Our answer fixes a two-level auxiliary, symmetry class and finite budget and proves a bound for all controls in the class. [Basilewitsch et al.](https://arxiv.org/pdf/2001.09107) analyze the unitary qubit and ancilla reset and resonance. Their [reservoir-engineering study](https://arxiv.org/pdf/1903.05059) considers tunable dissipative rates. Here the two local generators are fixed throughout the pulse.

Related submissions treat a [field-mediated oscillator schedule](https://github.com/OpenRSI-Foundation/physics-commons/issues/6639), a [different ideal-auxiliary cooling proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6605) and [slow-control steady cooling](https://github.com/OpenRSI-Foundation/physics-commons/issues/6767). The backward observable approach has a useful analogue in the oscillator schedule. The equal lengths of the two adjoint vectors, the two unequal damping rates in the half-angle comparison and the boundary for allowing a second interaction block are essential here. The scope is the resource choice in §1. General coherent control with arbitrary auxiliary dimension or arbitrary local unitaries remains outside this result.
