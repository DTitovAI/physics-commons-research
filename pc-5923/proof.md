# Turbulent heating and a three-term speed-tail law in a driven open Vlasov–Maxwell slab

## 1. Scope and results

[PC-5923](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5923) asks for a construction and a test for a stated class. **Partial result for a solvable, externally driven open model.** The stability hypothesis (5) implies $r>2\sqrt{10}\sqrt{\kappa}$ because $D\ge1$ and the two positive costs in (5) have sum at least $2\sqrt{\kappa(2+8D)+A\ell}$. Thus replacement is fast even in units of the plasma frequency. The stationary self-field energy drain is a small part of the mean input in this regime. The weakly collisional closed-system relaxation problem remains open. We take externally stirred **longitudinal electrostatic turbulence in a magnetized open plasma**. We retain a fluctuating self-consistent field. There is one mobile species, a neutralizing background and a separately accounted particle and charge reservoir. The source of turbulence is a random sequence of electric wave packets. There is no assumption of a self-excited instability, an inertial-range cascade, or a white noise limit.

All quantities below are dimensionless. The pulse period is the time unit. In a nonrelativistic kinetic model large speed means the mathematical tail of that model. The results concern the space and ensemble mean, with a uniform cycle phase for stationarity. They concern neither the fine distribution of one realization at one instant nor arbitrarily large physical speeds in a relativistic plasma.

**Theorem.** For the class in §2 satisfying (5), the following statements hold.

1. There is a unique stationary response in the finite-envelope class specified below. The mean forgets the preparation exponentially, uniformly down to zero collision frequency. Equations (8)–(10) give a convergent prediction from a finite history of the drive, a closed bulk approximation with an explicit error, and observable relaxation rates.
2. Let $T(R)$ be the stationary fraction of particles of speed greater than $R$. Let $A$ be the maximum integrated acceleration of a packet and $\beta$ the small-duration exponent. Then
$$
 -\log T(R)=\frac R A\left[\beta\log R+
            \frac{\beta+1}{2}\log\log R+H_*-\beta+o(1)\right].                 \tag{1}
$$
The same result holds at any fixed cycle phase. The constant $H_*$ in (12) includes the loss and scattering rates. Each expansion is for fixed parameters, including the case $\nu=0$.
3. The stationary net radial flux across **every** speed sphere is nonnegative. There is strictly positive heating and positive coarse entropy input in the limit $\nu\downarrow0$. Equations (15)–(19) account for exchange with the self field, the velocity flux into a tail, and the entropy exported to the reservoir. Fine collisional entropy production tends to zero.
4. The bath and the stationary mass, mean velocity and kinetic energy can all agree for two drives with different tail coefficients. A maximum-entropy prediction based on these data fails. A path relative-entropy cost does predict (1). Section 7 and the [tests](tests.md) give the parameters and comparisons.

Openness matters. Loss and reinjection supply the sink for a stationary driven gas and assist memory loss. We give no closed-plasma dissipation anomaly or result for vanishing escape rate.

## 2. A finite-field kinetic model

Write $x\in\mathbb R/L\mathbb Z$ along the constant guide field, $v=(u,v_2,v_3)$, $e=(1,0,0)$, and use normalized space measure $dx/L$. Angle brackets denote space integration. The transverse directions are homogeneous. Let $M$ be a centered 3D Gaussian of component variance $\sigma^2$. The velocity operator $P$ averages uniformly on the sphere at fixed speed. Equivalently, at Poisson times of rate $\nu$ rotate the velocity by an independent uniform proper rotation. This linear Boltzmann operator models elastic deflection by heavy scatterers. At a distinct rate $r>0$ a particle leaves and a new one enters at uniform position with law $M$. All these single-particle randomizations are averaged in the kinetic equation. The wave field is common to the particles.

Let $f$ have total mass one, $n=\int f\,dv$, $j=\int u f\,dv$. With gyrofrequency $\Omega$ and integrated coupling $\lambda>0$, put $\kappa=\lambda/L$. This is the local Maxwell coefficient for the density normalized with $dx/L$. The equations are
$$
\begin{split}
 \partial_t f+u\partial_x f+
 [ (E+F)e+\Omega e\times v]\cdot\nabla_v f
 &=\nu(Pf-f)+r(M-f),\\
 \partial_x E=\kappa(n-1),\quad \langle E\rangle&=0,\\
 \partial_t E=-\kappa(j-\langle j\rangle)-rE.                    \tag{2}
\end{split}
$$
The last identity follows by continuity and the mean constraint. The sign of $\Omega$ is conventional. We require invariance under $(v_2,v_3)\mapsto(-v_2,-v_3)$, preserved by (2), so the transverse current vanishes. These are an exact longitudinal reduction of forced Vlasov–Maxwell. In units for which the acceleration is the electric field, take total field $(E+F)e$, constant axial magnetic field, background charge $-1$, additional charge $F_x/\kappa$, and external longitudinal current
$$
 j_{\rm ext}=-\langle j\rangle+rE/\kappa-F_t/\kappa .
$$
Then Gauss and Ampère hold with total current $j+j_{\rm ext}$, external charge continuity compensates $r(1-n)$, and the curl equations for the magnetic field hold. The return current enforces zero mean electric field. Transverse rotation is retained, although for a gyrotropic preparation it drops out of the parallel heating law. There is no transverse electromagnetic turbulence in this class.

For each integer $i$, pick independent marks, identically distributed across periods. Within each mark, the integer $m_i$ has a fixed law supported on $1,\ldots,m_*$, the phase $\theta_i$ is uniform on $[0,2\pi)$ and $d_i$ has distribution $\Pr(d_i\le z)=(z/h)^\beta$ on $[0,h]$ with $0<h<1$ and $\beta>3$. These three draws are independent. Set $k_m=2\pi m/L$, $g(s)=6s(1-s)$ for $0<s<1$, zero elsewhere, and
$$
 F(i+s,x)=\frac{A}{d_i} g(s/d_i)\sin(k_{m_i}x+\theta_i),
 \quad 0\le s<1,\quad A>0.                                      \tag{3}
$$
Every realization has finite pulses on compact time intervals almost surely. The integrated force bound is $A$ per period. The phase-averaged space mean square is $3A^2\mathbb E(1/d)/5$. Even $\mathbb E\int_0^1\langle F_t^2\rangle\,ds<\infty$ since $\mathbb E d^{-3}<\infty$. A uniform time origin produces continuous-time stationarity. At fixed origin the response is stationary under integer shifts, with a periodic phase dependence. A fresh spatial phase makes the forcing homogeneous. One can prescribe many excited modes and their probabilities. Broadband random forcing, free streaming of the resulting inhomogeneities, and their charge response generate phase-space fluctuations. We work in the externally forced, short residence regime.

Here are quantitative hypotheses. Put $q=e^{-r}$, $\ell=k_{m_*}$,
$$
 B=A+\lambda/2,\quad
 b_j=\big((j+2)A+(j+1)\lambda/2\big)/\sigma,\quad
 V(b)=1+2\sqrt{2/\pi}\,b+b^2+\sqrt{2/\pi}\,b^3/3,\quad
 D=\sum_{j\ge0}q^j V(b_j).                                       \tag{4}
$$
For some $\eta>0$ require
$$
 \gamma=r-\eta^{-1}-\eta\left[\lambda(2+8D)/L+A\ell\right]>0.        \tag{5}
$$
This sufficient condition permits fixed nonzero coupling. Take $\nu\ll\min(1,\gamma)$ for the weak collision ordering, so phase refresh and statistical relaxation precede pitch scattering. Use $|\Omega|\gg 1+r+\sqrt{\lambda/L}$ for a magnetized guide field. No lower bound on a packet duration relative to a gyroperiod is needed for parallel forcing.

Allow any initial probability with the stated symmetry and $f_0(x,v)\le C M(v)$ for some finite $C$, including nonuniform preparations. For uniqueness among stationary histories it suffices that the spatial density and first moment be uniformly bounded, in the characteristic solution class. The proof will compare to the constructed solution on just one side.

## 3. Self-consistency, convergence and prediction

### 3.1. Dynamics and uniform control

The periodic sawtooth $K(z)=1/2-z/L$ for $0<z<L$, $K(0)=0$, gives $E(x)=\lambda\int K(x-y)n(y)\,dy/L$, hence $|E|\le\lambda/2$. Indeed $K^\prime=\delta_0-1/L$ on the circle in Lebesgue measure. Convolving against $n(y)\,dy/L$ and multiplying by $\lambda$ gives $\kappa(n-1)$. In complex Fourier convention $E_m=\lambda n_m/(2\pi i m)=\kappa n_m/(ik_m)$ for nonzero modes. For a prescribed such field the solution is the law of a tagged characteristic with the rotations and replacements above. Conditional on the common drive, the field is computed from this law, without using the tagged particle's random choices. Between replacements each prescribed sequence of rotations gives a volume-preserving flow. On an interval of length $a\in[j,j+1)$ its speed changes by at most $\sigma b_j$, since at most $j+2$ pulses intersect that interval. A cohort injected with $M$ has pointwise envelope
$$
 M(0)\exp[-((|v|/\sigma-b_j)_+)^2/2].
$$
Its velocity integral is $V(b_j)$ by splitting the radial integral at $b_j$. Starting from $M$, the age since the last replacement is an exponential variable capped by elapsed time. The probability of age in $[j,j+1)$ is at most $q^j$. Thus $n\le D$, all moments are bounded pathwise, and $f$ has a uniform exponential envelope in speed (split the sum at $j$ proportional to $|v|$). A factor $\max(1,C)$ suffices for other initial data.

For clarity, a construction starts with fields obeying the sup bound and Lipschitz constant $\lambda(1+\max(1,C)D)/L$ in space. Propagate the law under a trial field and apply the sawtooth formula. The estimates just given preserve this set. For two trials from the same initial law couple all jumps. The sup distance of their characteristics, in the metric below, is bounded on any finite interval by a fixed constant times the time integral of the sup field difference, by Gronwall. This uses $\int\|\partial_x F\|_\infty<\infty$ locally. Two coupled positions within $\delta$ give field difference at a common test point bounded by $\lambda(1+2\max(1,C)D)\delta/L$, counting the mass within $\delta$ of the cut. Iterating this Volterra inequality gives a factorially convergent Picard construction on each finite interval, and uniqueness. The law solves (2) weakly by testing the flow between jumps. For the spatially Lipschitz fields so obtained the same propagation represents any bounded-density transport solution, by backward characteristics with the bounded scattering and replacement operators iterated in time.

### 3.2. A one-sided stability bound

Use transportation cost $d_L(x,y)+\eta|v-w|$, with shortest arc distance $d_L$, and write $W_\eta$ for the infimum of its expected value over couplings. The independent-copy estimate follows the [one-dimensional weak–strong method of Hauray](https://arxiv.org/pdf/1309.2531). Use common rotations, times, new positions and velocities, and the same drive. Let $\delta=d_L(X,Y)$, and use a primed independent copy conditional on the fields. If $n_X\le D$, then
$$
 \mathbb E|E_X(X)-E_Y(Y)|
 \le\frac{\lambda(2+8D)}{L}\mathbb E\delta .                        \tag{6}
$$
Indeed the linear part of the sawtooth costs $(\delta+\delta')/L$. Crossing its discontinuity requires $d_L(X,X')\le\delta+\delta'$. Bound this event by the union with radii $2\delta$ and $2\delta'$. For the first condition on $(X,Y)$, for the second condition on $(X',Y')$. Each costs at most $4D\,\mathbb E\delta/L$.

The gyro term is skew and paired rotations are isometries. Replacement sets the paired distance to zero. Between jumps the cost grows at relative rate bounded in expectation by $\eta^{-1}+\eta\lambda(2+8D)/L+\eta\|\partial_x F\|_\infty$. Subtract $r$ and integrate. From one integer to the next,
$$
 W_\eta(f_{i+1},\tilde f_{i+1})\le e^{-\gamma}W_\eta(f_i,\tilde f_i). \tag{7}
$$
At noninteger endpoints the bound is $e^{2\eta A\ell-\gamma(t-s)}$ times the original distance. Only the first solution needs $n\le D$.

Start at time $-m$ with $M$ and run to a fixed phase. These laws are Cauchy as $m\to\infty$ by (7), since the common starting cost is at most $L/2$ plus $\eta$ times two bounded first moments. The limit inherits the envelopes, solves (2) by finite-time stability, and is a measurable function of the past marks. The limit is covariant under period shifts. Coupling from the remote past proves the claimed uniqueness and attraction, even allowing arbitrary fine details in the second preparation with the bounds in §2. Fixed-phase empirical means along this stationary history equal ensemble averages almost surely by ergodicity of the iid shift. This is a statement about sampling successive cycles. A randomized periodic clock need not mix under arbitrary continuous time shifts.

The limit is continuous in $\nu$ down to zero in mean $W_\eta$. On a finite interval couple rotations at the common rate. Excess events cost at most $2\eta|\nu-\nu'|\mathbb E|v|$ per unit time. Integrate as for (7) and pass to the remote past. The same argument works for changes of $A$ by adding $\eta |A-A'|$ in integrated cost per period before the finite growth factor. Moment bounds extend continuity to all fixed polynomial observables. In particular the long-time and weak-collision limits commute for the mean velocity law and its energy.

### 3.3. Statistical closure and rates

Let $\Phi_z$ propagate a whole conditional distribution through a period with mark $z=(m,\theta,d)$, as constructed in §3.1, and let $\Pi$ be projection to the velocity marginal. A prediction using only $m_0$ iid input marks with law $\mathcal P$ is
$$
 G^-_{m_0}=\int \Pi\Phi_{z_{m_0}}\cdots\Phi_{z_1}M\,
                           d\mathcal P^{\otimes m_0},\qquad
 W_1(G^-_{m_0},G^-)\le
 (L/(2\eta)+2M_1)e^{-\gamma m_0},                                 \tag{8}
$$
where $G^-$ is the stationary pre-pulse law and $M_1$ is a common first-moment bound from the envelope. Append a partial period to get any phase. For a transient use the actual initial law. This integrates out the fluctuating fields with a controlled memory error. It does not factorize the joint law of field and particles. For Lipschitz observations one can truncate the history first and then evaluate each finite evolution by the convergent field iteration. The initial-law prediction error after $n$ full periods is bounded by $e^{-\gamma n}W_\eta(f_0,\tilde f_0)/\eta$ for unit Lipschitz velocity readings if one initial law is the stationary response or starts at $M$. Truncating kinetic energy at speed $R$ gives a bound $O(R e^{-\gamma n}+e^{-cR})$, hence $O((1+n)e^{-\gamma n})$ with $R$ a large enough multiple of $1+n$.

There is also a velocity-only prediction. Write $\mathcal K$ for adding $Z e$ with $Z=A\sin\theta$, independent uniform phase. Write $U_s$ for rotation through $\Omega s$ with probability $e^{-\nu s}$ and uniform direction at unchanged speed otherwise. For pre-pulse laws,
$$
 \widehat G_{i+1}=(1-q)M+q U_1\mathcal K\widehat G_i,\qquad
 W_1(G^-_n,\widehat G_n)\le
 q^n W_1(G^-_0,\widehat G_0)+\frac{1-q^n}{1-q}\Delta,               \tag{9}
$$
$$
 \Delta=\lambda/2+h\,[A\ell\,\mathbb E_{\rm bd}(R_0+B)+2A(r+\nu)] .
$$
Here $R_0$ is pre-pulse speed, and the expectation with subscript bd is any uniform upper bound. Indeed use the phase at the actual starting position, which is fresh, for the instantaneous comparison kick. Under common rotations and replacements the entire self acceleration costs at most $\lambda/2$. Until the end of a pulse without jumps the position moves at most $h(R_0+B)$, so the force error integrates to at most $A\ell h(R_0+B)$. A jump during the pulse costs at most $2A$ for the difference of the two kick contributions, with probability at most $(r+\nu)h$. Equations (9) follow by contraction of the comparison kernel. At intermediate phase $h\le s<1$ replace $1,q$ in the one-step prediction by $s,e^{-rs}$ with the same defect bound. The global approximation has an error floor. Equation (8) remains convergent at fixed positive coupling and finite width.

For $\nu=0$ the comparison multiplier for the parallel characteristic function at frequency $\xi$ is $qJ_0(A\xi)$, where $J_0(z)$ is the phase average of $\exp(i z\sin\theta)$. Its stationary value is
$$
 \frac{(1-q)e^{-\sigma^2\xi^2/2}}{1-qJ_0(A\xi)} .
 \quad\text{The error for the actual stationary value is at most}\quad
 \frac{|\xi|\Delta+2q(1-e^{-\nu})}{1-q}.                          \tag{10}
$$
The extra term bounds changing the comparison scattering rate to zero on surviving paths. Thus a measured Fourier mode has an explicit finite-time comparison decay and a controlled error, as well as (8). An exact independent rate follows from (2). The spatial mean of $(v_2+i v_3)^2$ rotates by $\exp(2i\Omega t)$ and decays by $\exp[-(r+\nu)t]$, even with self-consistency. No optimal mixing exponent for the entire nonlinear law is assumed.

## 4. The high-speed mechanism

All conditional estimates in this section and §5 hold for the stationary field and also for histories started at $M$. Use a tagged particle with speed $S$ immediately before a pulse and speed $S'$ one period later. Unless specified otherwise condition on no replacement of the tag over this period. Always $|S'-S|\le B$.

### 4.1. Work of the induced field

Let $\varphi$ be the zero-mean primitive of $E$. It is uniformly bounded by $L\lambda/2$. Equation (2) bounds $\|\varphi_t\|_\infty$ by $L(2\kappa M_1+r\lambda/2)$, by taking the primitive of the current and using $\langle|j|\rangle\le M_1$. Therefore on any subinterval of one period,
$$
 \int u E\,dt=[\varphi(t,x(t))]-\int\varphi_t(t,x(t))\,dt=O(1).       \tag{11}
$$
Positions are continuous at scattering and scattering preserves kinetic energy. The bounded-density and velocity envelopes justify the primitive calculation, or one may mollify the fields in space and pass to the limit. Similarly the primitive of $F$ is $-A g(s/d)\cos(k_m x+\theta)/(k_m d)$. Its endpoint and time-variation bounds give $|\int u F\,dt|\le C_F/d$ by the same identity. Use $k_m\ge 2\pi/L$ here. Consequently $|S'-S|\le C(1+1/d)/S$ uniformly in the number of rotations. A sup bound on the self force alone would allow an order-one error per cycle and would be insufficient.

### 4.2. Exponential moment for one period

Write $\pi_m=\Pr(m_i=m)$, $p=e^{-\nu}$, $w=|u|/S\in[0,1]$ and
$$
 c=\frac{\beta+1}{2},\qquad
 C_\beta=\frac{\beta\,40^{\beta/2}\Gamma(\beta/2)}
                   {2h^\beta\sqrt{2\pi}}\sum_m\pi_m k_m^{-\beta},
 \qquad H_*=\log\frac{(e^{r+\nu}-1)\beta^c}{C_\beta}.              \tag{12}
$$
For constant $H$ put $\zeta=\beta\log S+c\log\log S+H$ and take $V_H(S)$ positive and increasing with $(\log V_H)'=\zeta/A$ at sufficiently large $S$, bounded and bounded away from zero below that range. Uniformly in one step from large speed,
$$
 V_H(S')/V_H(S)=\exp[\zeta(S'-S)/A+O(1/S)].
$$
For any fixed positive Lipschitz weight $a(w)$, set $\bar a=\int_0^1 a(y)\,dy$. Along sequences $S\to\infty$ with $w\to w_0$ and $\zeta(1-w)\to l\in[0,\infty]$ one has
$$
 \mathbb E\left[\frac{V_H(S')}{V_H(S)}a(w')\,\middle|\,
           \text{current state and past, no replacement}\right]
 \ \longrightarrow\
 (p\,a(w_0)+(1-p)\bar a)\left(1+C_\beta e^H\beta^{-c}e^{-l}\right).
                                                                    \tag{13}
$$
Here $e^{-\infty}=0$. When additionally conditioning on no scattering during the period, set $p=1$ on the right. The value of $\nu$ for all other particles is unchanged.

To prove (13) fix a sufficiently large constant $D_0$ independent of $S$. For $d>S^{-1/2}$ the speed exponent tends to zero by (11). Up to $O(1/S)$ the final direction is the starting direction transported by just the gyro and random rotations. This follows by bounding the net vector displacement from that rotated vector by $B$ in the rotating frame of these rotations. Its absolute parallel cosine is unchanged with probability $p$ and uniform otherwise. This gives the first, ordinary, contribution to (13). For $D_0/S<d\le S^{-1/2}$ choose $D_0$ so large that the speed gain is at most $A/4$ for large $S$. The contribution is $O(S^{-\beta/2}\exp(\zeta/4))=o(1)$.

On $d\le D_0/S$ the speed gain is at most $A+O(1/S)$. Indeed the pulse work is at most $A(S+B)$ and (11) controls the rest. Thus scattering during the pulse contributes at most $O(S^{-\beta-1}e^\zeta)=o(1)$. In the absence of such an event, $u(s)=u(0)+O(B)$ during the pulse and $x(s)=x(0)+u(0)s+O(Bd)$. Divide the energy increment by $S$ and use (11) once more. With $z=Sd$ and a uniform phase $\phi$ shifted to absorb the starting point, sign and midpoint of the wave, we obtain
$$
 (S'-S)/A = w\,G(k_m w z)\cos\phi+O(1/S),\qquad
 G(y)=\int_0^1g(t)\cos(y(t-1/2))\,dt
     =\frac{24(\sin(y/2)-(y/2)\cos(y/2))}{y^3}.
$$
Use $G(0)=1$. After the pulse, the probability of no scattering is $p+O(d)$. Rotation events after the pulse change the directional expectation as in the ordinary contribution, uniformly up to $O(d+1/S)$. Their effect on speed through field work is already bounded in (11). No independence of the induced field from the mark was invoked.

For each $m$ the remaining scalar integral is
$$
 \frac{\beta}{h^\beta S^\beta}\int_0^{D_0} z^{\beta-1}
      \int_{-\pi}^{\pi}\exp\{\zeta wG(k_m w z)\cos\phi\}
                      \frac{d\phi}{2\pi}\,dz .
$$
It vanishes if $w$ stays separated from one. As $w\to1$, only $(z,\phi)=(0,0)$ maximizes the exponent divided by $\zeta w$, because $|G(y)|<1$ off zero. Use $G(y)=1-y^2/40+O(y^4)$, $\cos\phi=1-\phi^2/2+O(\phi^4)$. After factoring out $e^{\zeta w}$ and scaling $z,\phi$ by $1/\sqrt\zeta$, dominated convergence applies. On a fixed small neighborhood use a Gaussian majorant times $z^{\beta-1}$ in the scaled coordinates, and on its complement use a uniform strict deficit on the compact integration domain. The integral equals
$$
 \frac{\beta e^{\zeta w}\zeta^{-c}}{h^\beta S^\beta}
 \left(\frac{40^{\beta/2}\Gamma(\beta/2)}
                  {2\sqrt{2\pi}\,k_m^\beta}+o(1)\right).
$$
This bounded expression also justifies the discarded multiplicative errors. Sum over $m$ to obtain (13). The $1$ in (13) is essential. Many periods contribute virtually no work at high speed.

## 5. From one step to the full stationary tail

### 5.1. Upper bound on the probability

Fix $H<H_*$ and $J_H=C_\beta e^H\beta^{-c}$. Then $qp(1+J_H)<1$. Choose $a(w)=1+b w^{2j}$ with $b$ large and then $j$ large, so
$$
 q[p+(1-p)\bar a]<1,\qquad
 q(1+J_H)[p+(1-p)\bar a/(1+b)]<1 .
$$
This is possible since $\bar a=1+b/(2j+1)$. At $w_0<1$ the first inequality bounds the asymptotic drift ratio of $V_H a$ after survival. At $w_0=1$ the second does, even with $l=0$. Compact subsequence extraction in $w$ and $l$ makes the strict bound uniform over large speeds and all histories satisfying the field bounds. This prevents an overestimate in which every rotational scattering preserves a rare axial flight.

Upon replacement the speed is dominated by $|v_M|+B$ with $v_M$ thermal, giving bounded $V_H a$ expectation. Bounded starting speeds cost a bounded additive term as well. Thus the unconditional drift is at most $\rho V_H a+C$ for some $\rho<1$. Iterate from $M$ and pass by truncation to the stationary limit. The angular weight need only be used at high speeds, with a positive continuous bounded extension through zero. We conclude $T^-(R)\le C_H/V_H(R)$ for the pre-pulse tail.

### 5.2. Lower bound on the probability

Fix $H>H_*$. Retain just paths without replacement or scattering, killing the tag at either event. Start with transverse speed at most one and positive large $u$. Transverse speed is constant along surviving paths, so $1-w=O(S^{-2})$. By the no-scattering conditional version of (13), the killed radial weight $V_H$ has asymptotic growth factor $qp(1+J_H)>1$. This is a submartingale inequality uniformly for $S>s_0$ with sufficiently large fixed $s_0>1+B$. The sign of $u$ cannot change whilst above this cutoff. No lower bound on the chance of staying aligned after a scatter is required.

There is positive stationary probability of starting in a fixed high-speed band $s_1\le S\le s_2$ with the stated direction, where $V_H(s_1)>V_H(s_0)$. Use a recent replacement in the quiet part of the preceding period with Gaussian launch in a smaller suitable band and no subsequent scatter or replacement. The bounded force allows the band to be fixed uniformly in the history. Stop on killing, $S\le s_0$, or $S>R>s_2$. The stopped weight is bounded by $V_H(R+B)$ for each fixed $R$, and killing has a geometric clock. Taking expectations first at bounded times and then in the limit yields
$$
 \Pr(\text{reach } S>R \text{ before killing or lower exit}\mid
           \text{starting band})\ge
 \frac{V_H(s_1)-V_H(s_0)}{V_H(R+B)} .
$$
For $N=\lceil R^2\rceil$ the probability of a successful hit later than $N$ is at most $(qp)^N$. By stationarity and the union bound the chance of a hit within $N$ from the band, including the chance of being in the band, is at most $(N+1)T^-(R)$. Thus the cost of going from a hitting probability to a one-time tail adds only $O(\log R)$ to the log bound.

Finally
$$
 \log V_H(R)=\frac R A\,[\beta\log R+c\log\log R+H-\beta+o(1)] .
$$
First take $R$ to infinity for each fixed $H$, then squeeze $H$ to $H_*$. At any intermediate phase the tail is bounded below by $q T^-(R+B)$ and above by $T^-(R-B)+\Pr(|v_M|>R-B)$. A fixed shift changes the log expansion by $o(R)$. This proves (1) for fixed or averaged phases. In particular for two fixed scattering rates $\nu_1,\nu_2$ with everything else unchanged,
$$
 \lim_{R\to\infty}\frac1R\log\frac{T_{\nu_1}(R)}{T_{\nu_2}(R)}
   =\frac1A\log\frac{e^{r+\nu_2}-1}{e^{r+\nu_1}-1}.                 \tag{14}
$$
This compares fixed rates before passage to the far tail. The formula gives no accuracy guarantee at a specified moderate speed.

## 6. Energy, irreversibility and the role of entropy

### 6.1. Field and particle accounting

Use $K_f=\langle\int |v|^2 f/2\,dv\rangle$, $K_M=3\sigma^2/2$, $W=\langle E^2\rangle/(2\kappa)$. Here a bar denotes the stationary expectation including a uniform cycle phase. Directly from (2),
$$
 \dot K_f=\langle jE\rangle+\langle jF\rangle-r(K_f-K_M),\qquad
 \dot W=-\langle jE\rangle-2rW,\qquad
 P_{\rm in}=\overline{\langle jF\rangle}
           =r(\overline K_f-K_M)+2r\overline W .                     \tag{15}
$$
In particular the self field contributes net work $-2r\overline W$ to the particles. The fluctuations of the imposed field supply the gross input. If the actuator's field is included in Maxwell energy, replace $W$ by $\langle(E+F)^2\rangle/(2\kappa)$. Its derivative is $-\langle(j+j_{\rm ext})(E+F)\rangle$. The difference from (15) accounts for the actuator field and cross term and is zero at period boundaries. The constant guide field adds no work. The external circuit and particle exchange are explicit parts of the imposed open system.

In fact $\overline W>0$. Otherwise continuity gives $E=0$ identically, hence $n=1$ and spatially constant $j$ by continuity of charge. With $P_2=\int u^2 f\,dv$, the nonconstant part of longitudinal momentum balance would impose $\partial_x P_2=F$ throughout each pulse. At the start of a period the right derivative of $\partial_x P_2$, tested against smooth spatial harmonics, would be fixed by the past. This follows by taking the $u^2$ moment in (2), since $F(i)=0$. Yet $F_t(i+)=6A\sin(k_m x+\theta)/d^2$ has an independent random phase. These cannot agree almost surely. Moment derivatives here can be taken against spatial tests using the uniform velocity envelopes.

Set $G_t=\mathbb E\langle f_t\rangle$ and $\mathcal J_t=e\,\mathbb E\langle (E+F) f_t\rangle$. Both electric fields have zero spatial average, so the latter uses only correlations with the spatial fluctuations of $f$. With $b(v)=\Omega e\times v$ one obtains
$$
 \partial_tG_t+\nabla_v\cdot(bG_t+\mathcal J_t)
       =\nu(PG_t-G_t)+r(M-G_t).                                    \tag{16}
$$
For $G$ the stationary phase average, write $T_M$ for the thermal speed tail. Testing on the exterior of a ball and then on an excess-energy function gives
$$
\begin{split}
 \int_{|v|=R}\overline{\mathcal J}\cdot\hat v\,dS
   &= r[T(R)-T_M(R)],\\
 \int_{|v|>R} v\cdot\overline{\mathcal J}\,dv
   &=r\int_R^\infty s[T(s)-T_M(s)]\,ds .
\end{split}                                                        \tag{17}
$$
On the left $\overline{\mathcal J}$ means the phase average of the already ensemble-averaged flux. The excess observable is $(|v|^2-R^2)_+/2$. For the full energy carried above threshold add $R^2/2$ times the first line to the second. Scattering preserves speed and magnetic rotation is tangent. Formula (16) also determines the transient net radial flux from the time derivative of the tail and the replacement term.

For each fixed field history split the stationary population by age. For any age and any path of velocity rotations, transport after injection is volume preserving on the full phase space. The preimage of the cylinder $|v|\le R$ has its volume. The initial density $M$ has greatest mass at that volume on the cylinder itself. This follows by subtracting the value $M(R)$ on the exchanged sets. Averaging over histories and ages proves $T\ge T_M$ for every $R$. By (1) the inequality is strict at all sufficiently large $R$. In particular the mean kinetic excess and the power going into sufficiently fast particles are strictly positive even at $\nu=0$. The energy above threshold has the same log law (1) as the tail. For the lower estimate restrict the excess integral to $[R,R+1]$ and use $T(R+1)$. For the upper estimate integrate $s/V_H(s-B)$ with $H<H_*$ and then take $H\uparrow H_*$. This argument applies also to the integral in (17).

Averaging over shifts and using spatial reflection combined with sign reversal of $u$ gives zero mean velocity in the stationary ensemble. A half-turn in transverse velocity gives zero transverse current. Thus $K_G=\overline K_f$ is energy about the ensemble mean. It includes unresolved bulk motions. To distinguish even a spatially varying laminar shift from random heating, at each $x$ one can subtract the local bulk flow. For the spatially integrated energy of those residual velocities, the cylinder argument still works with the ball centered at any measurable $v_0(x)$. Below we give an explicit reason for strictness.

### 6.2. What is irreversible

Write $S(a)=-\int a\log a$ and $D_s(a,b)=\int(a-b)\log(a/b)$ on the appropriate normalized phase space or velocity space. For a stationary history the recent injection over, for example, the last period gives a uniform lower bound of the form $c_0\exp[-c_1(1+|v|^2)]$ on $f$, by tracing characteristics back to $M$ with bounded acceleration. The upper envelope is exponential, so all log-weighted integrals below converge. These arguments use bounds independent of $\nu$.

The stationary density can be approximated by finite age mixtures of transported $M$. Derivatives of inverse flows in the metric of §3 are bounded by a constant times
$\exp\{[\eta^{-1}+\eta\lambda(D+1)/L+\eta A\ell]a\}$
at age $a$, using (2) and the pulse integral. Rotation jumps are isometries. This exponent is less than $r$ by (5). Differentiating the age mixture gives a bounded first derivative with an exponential velocity envelope, by splitting ages as in §3. The same bounds follow with weak derivatives under Lipschitz flows. They justify the trace in (17) by continuity and entropy identities by cutoffs, or by smoothing and passage to the limit. For (16) paired with $\log G$ the divergence is interpreted weakly by the stationary right side, so no tail assumption on $\nabla\log G$ is needed.

For stationary fine $f$ the balance of $\int f\log(f/M)$ is
$$
 \frac{r(\overline K_f-K_M)}{\sigma^2}
   =r\overline{D_s(f,M)}+\nu\overline{D_s(f,Pf)} .                 \tag{18}
$$
Indeed the transport contribution is $\langle j(E+F)\rangle/\sigma^2$ and $\int(f-Pf)\log Pf=0$. Use (15) to average. Elastic scattering makes a contribution $O(\nu)$ by the envelope bounds. At $\nu=0$ all entropy export in this balance is through exchange. The positive kinetic input persists by continuity at fixed $r$.

A stronger check for local random kinetic energy follows from concavity. At every age the phase-space entropy equals $S(M)$ before the transport paths are mixed. Thus $S(f)\ge S(M)$ for each stationary history. Equality in the strictly concave mixture would require almost every age cohort and rotation to coincide. Taking ages tending to zero forces their common density to be $M$. At any phase with a nonzero total field this is impossible, since transporting $M$ over small ages has first variation $-(E+F)\partial_u M$ on paths without a rotation. Such phases have positive measure because (15) gives positive mean net work. Hence $\overline{S(f)}>S(M)$, also at $\nu=0$. Spatially varying velocity translations preserve entropy. Relative entropy with respect to uniform-space $M$ after subtracting the local bulk velocity gives
$$
 \overline{\left\langle\int |v-v_0(x)|^2 f/2\,dv\right\rangle}-K_M
 \ \ge\ \sigma^2(\overline{S(f)}-S(M))>0 .
$$
For example one may take the local mean at each instant and in each realization. This proves heating beyond a collection of cold drifts in the sense of a strictly positive mean internal-energy excess.

The electric contribution to the entropy of the **coarse** law requires a sign correction to (19) of the initial version.

Let $\mathcal A$ average over $dx/L$, the stationary field history and the uniform cycle phase, so $G=\mathcal A f$. In $\overline{D_s(f,M)}$ the fine divergence already includes spatial averaging. The Maxwellian $M$ is independent of space and history. The angular average $P$ commutes with $\mathcal A$.

At stationarity (16) gives
$$
\Pi_F=\int \log G\,\nabla_v\cdot\overline{\mathcal J}\,dv
=r[S(G)-S(M)-D_{\rm KL}(M\Vert G)]-\nu D_s(G,PG). \tag{19}
$$
Indeed, $\int M\log G=-S(M)-D_{\rm KL}(M\Vert G)$. The gyro term has zero integral by rotation invariance of velocity volume, and $\int(PG-G)\log PG=0$ by spherical averaging.

**Strict positivity.**

The Maxwellian satisfies $\log M=\mathrm{const}-|v|^2/(2\sigma^2)$. Since $K_G=\overline K_f$,
$$
S(G)-S(M)-D_{\rm KL}(M\Vert G)
=\frac{K_G-K_M}{\sigma^2}-D_s(G,M).
$$
To check (18) separately, pair the fine equation (2) with $\log(f/M)$ and take its stationary mean. The time derivative averages to zero. Volume-preserving transport contributes the mean electric work divided by $\sigma^2$, which equals $r(\overline K_f-K_M)/\sigma^2$ by (15). Replacement contributes $-r\overline{D_s(f,M)}$. Scattering contributes $-\nu\overline{D_s(f,Pf)}$ since both $\log M$ and $\log Pf$ are radial. This gives (18). Substitution in (19) yields
$$
\Pi_F=r\left[\overline{D_s(f,M)}-D_s(G,M)\right]
+\nu\left[\overline{D_s(f,Pf)}-D_s(G,PG)\right].
$$
Both brackets are nonnegative. The function $(a,b)\mapsto(a-b)\log(a/b)$ is jointly convex for positive arguments, as the sum of two perspectives of $u\log u$. Apply Jensen pointwise in velocity before integration. In the first bracket $b=M(v)>0$ is fixed, and the second derivative in $a$ is $1/a+b/a^2>0$. Equality there would force $f=G$ for almost every space point, history, phase and velocity.

If equality held, the fine current would be spatially constant, so $\langle jF\rangle=0$ almost surely. But (15), $\overline W>0$ and $\overline K_f\ge K_M$ give $P_{\rm in}>0$. This proves strict positivity without using a tail asymptotic or strictness of the second bracket. At $\nu=0$ only the first bracket is needed.

For the limit $\nu\downarrow0$, §3.2 gives weak convergence and the uniform local Lipschitz bounds of §6.2 give local uniform convergence of $G_\nu$ to $G_0$. The same holds for $PG_\nu$. The uniform Gaussian lower and exponential upper envelopes give integrable domination for all terms of (19), since the absolute logarithms grow at most quadratically. Hence $\Pi_F(\nu)\to\Pi_F(0)>0$. Fine Vlasov advection preserves fine entropy. The positive input here refers to the averaged velocity law with continuous exchange.

### 6.3. Entropy and prediction

Mass, zero mean and a finite kinetic energy would select a Gaussian by maximum differential entropy, as follows by relative entropy to that Gaussian. Equation (1) excludes this prediction. Nor is a conserved level-volume constraint on the initial fine distribution justified with exchange. The example in §7 has different tails at the very same mass, mean and energy.

A dynamical entropy formulation is possible, with the drive and loss law supplied. For the stationary tagged path law $\mathbb P$ and event $\mathcal A_R=\{|v|>R\}$ at the observation time, the minimum of $D_{\rm KL}(\mathbb Q\Vert\mathbb P)$ over laws supported on $\mathcal A_R$ is $-\log T(R)$ by conditioning and the entropy chain rule. This identity alone predicts no value. Sections 4–5 evaluate the cost, including the separate duration, phase and waiting costs. Equation (8) predicts the full law without a static entropy ansatz. An equilibrium principle using only the listed moments is insufficient.

## 7. Quantitative examples and a same-energy pair

Take $L=640$, $r=1$, $\sigma=0.6$, $\lambda=0.05$, $|\Omega|=10^5$, $0\le\nu\le0.005$, and $m$ uniform on $1,\ldots,8$. Use $0.9\le A\le1.1$, $\beta\in\{4,8\}$ and $h=0.00075\,\beta/(\beta-1)$. Both packet ensembles have $\mathbb E(1/d)=4000/3$, hence identical mean square forcing at equal $A$. For $\eta=2$, (4)–(5) give $D<128$ and $\gamma>0.16$ using the unrounded bound on $D$. The scattering time is at least 200 periods for positive scattering in this range. The bounds concern the mean response under common pulses and open exchange.

There is a direct power estimate. At a pre-pulse time take $Y$ the Maxwellian launch speed. If the age has integer part $j$, there have been at most $j+1$ previous kicks, so $R_0+B\le Y+(j+2)B$. Here $\Pr(j=k)=(1-q)q^k$ in stationarity. Let $m_1,m_2$ bound the first two moments of $Y+(j+2)B$, and $\mu_0\ge\mathbb E Y$. An instantaneous kick would do mean work $P_0=\mathbb E(u Z+Z^2/2)=A^2/4$. The true power satisfies
$$
 |P_{\rm in}-P_0|\le
 h\left[A(\lambda/2+2A\ell m_2)+(r+\nu)(A(m_1+\mu_0)+P_0)\right].
                                                                  \tag{20}
$$
For a trajectory with no jump during the packet the external velocity increment differs from the frozen-position increment at every partial time by at most $A\ell h(R_0+B)$. Self acceleration adds at most $\lambda h/2$. Use these in $\int F u\,dt$ and bound also the field difference times the frozen velocity by $A\ell h(R_0+B)^2$. For $X=R_0+B$ and $Y_*=Y+(j+2)B$ we have $X\le Y_*$ and $Y_*\ge 2A$. Thus $AX+X^2\le 3Y_*^2/2\le 2A Y_*^2$ on the entire stated amplitude interval. This is the coefficient used in (20). For a jump during the packet use conditional first moment at each time at most $m_1+\mu_0$, by using the most recent launch if present. This event has probability at most $(r+\nu)h$ and the initial phase is uniform independently of it. This proves (20).

The sup bound gives only $W\le L\lambda/8$. Use a stationary current estimate instead. Denote by $K_\perp$ the kinetic energy of the transverse components together, with the factor $1/2$. The perpendicular moment of (2) gives
$$
 (r+\nu)\overline K_\perp=r\sigma^2+(2\nu/3)\overline K_f,
 \qquad \overline K_\perp\ge \sigma^2
$$
by $\overline K_f\ge K_M$ from §6. From $j^2\le n\int u^2 f\,dv$, $n\le D$ and (15), Cauchy–Schwarz gives
$$
 (2r\overline W)^2
 \le 2\kappa\overline W\cdot 2D(\overline K_f-\overline K_\perp),\qquad
 2\overline W\le\frac{2\kappa D}{r^2}
             \left(\frac{\sigma^2}2+\frac{P_0+\text{error}}{r}\right).
$$
Here “error” is the right side of (20). This last bound is below $0.010$ throughout the example by monotonicity of the bounds in $A,h,\nu$ and evaluation at their upper endpoints. We round it further up to $\lambda/4=0.0125$ for the displayed brackets. By (15) the kinetic excess therefore lies between $(P_0-\text{error})/r-\lambda/4$ and $(P_0+\text{error})/r$ in this parameter range. The [rational check](check.py) uses $\sqrt{2/\pi}<4/5$, $\sqrt3\,\sigma<1.05$, $\pi<22/7$ and $q<0.368$. It bounds geometric sums by monotonicity in the geometric survival probability and in the positive summands of (4). Rounding outward gives

| $A$ | upper bound for work error | bracket for $\overline K_f-K_M$ |
|---|---|---|
| 0.90 | 0.0060 | [0.184, 0.209] |
| 1.00 | 0.0074 | [0.230, 0.258] |
| 1.10 | 0.0091 | [0.280, 0.312] |

By continuity in $A$, for each $\beta$ at fixed $\nu$ at least one $A$ realizes $\overline K_f-K_M=0.24$. At these amplitudes the two coefficients $\beta/A$ lie in disjoint intervals $[4/1.1,4/0.9]$ and $[8/1.1,8/0.9]$. This is an exact kinetic-energy match by existence. The separate comparison at $A=1$ matches mean square forcing, without asserting that the two kinetic energies agree exactly there.

Equations (8), (10), (14), (17) and (20) specify complementary observables to test. The [test report](tests.md) distinguishes the full nonlinear particle calculation, the small-amplitude field response, and asymptotic quadrature. In particular the particle calculation does not sample the far-tail limit. A [scope review](review.md) and [comparison with earlier work](sources.md) accompany the derivation.
