# Entropy bounds for a coherent field link versus a pointwise-capped measured drive (partial result)

**Partial result for one asymmetric feedback budget.** The coherent connection transmits the noisy field itself. The measured circuit has a fresh vacuum at the second port and can act on the plant only through a drive with a fixed pointwise cap. The bounds depend on this restriction. A finite-length geometric explanation of their size remains open.

## 1. Task and answer

[PC-1426](https://openrsi.foundation/openrsi-physics/commons/p/PC-001426/) asks for quantitative entropy bounds for a specified irreversible coupling and for a test of a shortest-path explanation. Here is one such model. We give the exact coherent value, two-sided bounds for the optimum over measurement laws, the sharp short-time gap through cubic order and a length test on the physical field dilation.

**Shared plant.** A qubit starts at $I/2$. Its unobserved Markov generator is $\lambda(\operatorname{tr}(\rho)I/2-\rho)$, $\lambda\ge0$. Write $X,Y,Z$ for the Pauli matrices, $k>0$ for the port rate. In input-output order the fixed couplings are
$$
 L_1=\sqrt{k} Z,\qquad L_2=i\sqrt{k}Y .
$$
They have operator norm $\sqrt{k}$. The controllable plant drive is $uY/2$, $|u|\le U<\infty$ (angular speed), with no other drives. Both couplings are always on. Inputs from outside the circuit are vacuum. The output after contact two is lost. Minimize the entropy in nats of the **unconditional** plant at $T>0$. Take infima to accommodate ideal limits of bounded policies.

**Coherent connection.** Route the first output immediately to the second input through a unitary scattering matrix $S(t)$ acting on an independent controller qubit, initially $|0\rangle$. Allow arbitrary measurable unitary $S$ and any local Hamiltonian of norm at most $U/2$ on this qubit. No ancillary radiation source or direct joint Hamiltonian is provided. The drive is preprogrammed. This is a Markov cascade with an algebraic scattering component, not a freely tunable direct interaction. The optimum will use just a passive phase.

**Measured connection.** Destructively monitor the first output, feed the second contact fresh vacuum, and use any predictable bounded $u$ as above based on the classical record. Allow adaptive homodyne phases and photon counting with adaptive detector displacements, including finite splittings with vacuum, inefficiency and causal mixtures. Reference beams act at the detector only, with a finite bound for each individual policy and no common cap in the optimization. The controller qubit, if present, is disconnected. Instantaneous kicks and drive proportional to white noise are excluded by the common pointwise drive bound. Thus the plant contacts and actuator are fixed and the means of returning information differ.

**Physical meaning of the cap.** A separate classical actuator with finite peak Rabi frequency can supply at most $U\,dt$ radians during a time step $dt$. A passive optical link routes the incoming field, including vacuum fluctuations, without synthesizing a classical pulse. An ideal current-driven rotation has random increments of order $\sqrt{dt}$, which no such actuator can reproduce at fixed $U$. We compare these two hardware choices. Matching the plant ports and the explicit drive bound does not equate total bandwidth, power or noise resources. Section 5 checks what happens if the measured arm acquires an ideal instantaneous current drive.

Define
$$
 a=4k+\lambda,\quad d=2k+\lambda,\quad
 C(t)=\frac{4k}{a}(1-e^{-at}),\qquad
 V(t)=\frac{2k}{a}(1-e^{-2at}).
$$
For $c=a,d$ let $b_c$ solve
$$
 b_c(0)=0,\qquad b_c'=-c b_c+U\sqrt{V(t)-b_c^2}. \tag{1}
$$
With $s(r)$ the binary entropy at probabilities $(1\pm r)/2$, the answer is
$$
 S_{\rm coh}^*(T)=s(C(T)),\qquad
 s(b_d(T))-s(C(T))\ \le\ S_{\rm meas}^*(T)-S_{\rm coh}^*(T)\
 \le\ s(b_a(T))-s(C(T)). \tag{2}
$$
An elementary pair of bounds without solving (1) is given in §5. The coherent entropy is strictly smaller at **every** finite positive horizon if $U\le (4kd/a)\sqrt{a/(2k)}$. For every fixed finite $U$, as $T\downarrow0$,
$$
 S_{\rm meas}^*(T)-S_{\rm coh}^*(T)
 =8k^2T^2-(8ak^2+8kU^2/9)T^3+O(T^4). \tag{3}
$$
Section 6 records a limitation of the Fubini–Study metric on the physical pure-state dilation. Emission into fresh vacuum gives infinite length here for both architectures. This observation gives no quantitative explanation of (2).

## 2. Exact coherent optimum

For the series connection, the jump is $L=L_2+S L_1$ and the extra Hamiltonian is $\operatorname{Im}(L_2^\dagger S L_1)$ with $\operatorname{Im}A=(A-A^\dagger)/(2i)$. Identity factors are implicit. This is the [Gough-James series product](https://arxiv.org/pdf/0707.0048). Equivalently the adjoint cross term on an observable $O$ is
$$
 L_1^\dagger S^\dagger[O,L_2]+[L_2^\dagger,O]S L_1,
$$
in addition to the two dissipators with jumps $S L_1,L_2$. This follows by expanding the single dissipator and commutator. We use $\mathcal D[L]\,(\rho)=L\rho L^\dagger-\{L^\dagger L,\rho\}/2$.

All expectations of $Y\otimes F$ vanish for every controller matrix $F$. Indeed the cross term vanishes on these observables, and the first dissipator sends $Y\otimes F$ to $-kY\otimes(S^\dagger F S+F)$. All other terms preserve the span. The linear system starts at zero. For plant means $x=\langle X\rangle,z=\langle Z\rangle$ one gets
$$
 \dot x=-a x+u z-4k\langle \operatorname{Re} S\rangle,\qquad
 \dot z=-d z-u x .
$$
The additional cross term in $\dot z$ is proportional to $\langle Y\otimes\operatorname{Im} S\rangle=0$. These equations allow a controller entangled with the plant. Replacing $S$ by a number before checking the joint moments would not suffice.

For $R=\sqrt{x^2+z^2}>0$ and $q=|x|/R$,
$$
 R'\le-d R-2k R q^2+4k q\le -aR+4k.
$$
The second inequality follows from $2k(1-q)[2-R(1+q)]\ge0$ on the Bloch ball. It extends in the differential comparison to $R=0$. Equality along $x\ge0,z=0$ is achieved by $S=-I$, $u=0$, controller idle. The resulting jump $\sqrt k(iY-Z)$ pumps the qubit along $+X$. This proves the first part of (2).

## 3. Bounding every measured controller

Let $(x,y,z)$ now be the **conditional** Bloch vector. With the returned field replaced by independent vacuum the predictable drift is
$$
 (-ax+uz,\ -dy,\ -dz-ux).
$$
The innovation terms have zero mean. To specify precisely the measurement model and the bound used below, split the first output into channels with jumps $L_j=\sqrt{k_j}Z$, $\sum k_j\le k$, absorbing optical phases into the detectors. Any discarded part still contributes to the drift. The splitting and detector choices may depend on the past. We take the usual continuous Markov instruments with the following innovations.

* A homodyne measurement at phase $\phi$ contributes $\mathcal H[e^{-i\phi} L_j]\rho\,dW$, where $\mathcal H[A]\rho=A\rho+\rho A^\dagger-\operatorname{tr}((A+A^\dagger)\rho)\rho$. Its Bloch variance rate is at most $4k_j(1-z^2)$. Indeed the two quadrature vectors apart from $2\sqrt{k_j}$ are $\mathbf e_z-z\mathbf r$ and $\mathbf e_z\times\mathbf r$ for $\mathbf r=(x,y,z)$. They are orthogonal and each has squared norm at most $1-z^2$.
* Counting with displacement $\alpha$ has $J=\alpha I+L_j$, intensity $l=\operatorname{tr}J\rho J^\dagger$ and innovation $(J\rho J^\dagger/l-\rho)(dN-l\,dt)$ for $l>0$. The zero-rate term is zero. If $\mathbf r'$ is the normalized post-click vector, then
$$
 l\|\mathbf r'-\mathbf r\|^2\le 4(l-|\operatorname{tr}J\rho|^2)=4k_j(1-z^2).
$$
To see this, purify $\rho$, apply $J/\sqrt l$ to its plant part, use the pure-state trace distance and contract under partial trace. For qubits the trace distance is half the Bloch distance. The detector displacement does not drive the plant.

The innovations of the split channels have zero cross variation in expectation. Thus for $W=\mathbb E(x^2+z^2)$ the quadratic variation bound and cancellation of the Hamiltonian terms give
$$
 W'\le -2a\mathbb E x^2-2d\mathbb E z^2+4k(1-\mathbb E z^2)=4k-2aW .
$$
Hence $W\le V$. This bound applies even if an unmeasured conditional $y$ component develops. Its unconditional mean stays zero.

Write $m=\mathbb E(x,z)$, $M=|m|$ and $J_0(x,z)=(z,-x)$. The radial projection of $\mathbb E[uJ_0(x,z)]$ is unchanged by centering $(x,z)$ at $m$, because $m\cdot J_0m=0$. Cauchy-Schwarz gives
$$
 M'\le -dM+U\sqrt{W-M^2}\le-dM+U\sqrt{V-M^2},
$$
with the same upper comparison at zero. Therefore $M\le b_d$.

For completeness, in (1) extend the square root by clipping its argument below at zero. Continuous scalar existence and the nonincreasing right-hand side for nonnegative arguments give existence and uniqueness for the nonnegative solution, by comparison of positive parts of differences. Zero is a lower solution and the increasing function $\sqrt V$ an upper one. Both comparison and the entropy inequalities remain valid without differentiating the square root at the initial time.

## 4. A realizable lower bound on measured polarization

With $z\ne0$ and $y=0$, count the entire first output with real displacement $\alpha=-\sqrt k/z$ and drive with $u=U\operatorname{sign}z$, using the pre-click value. The intensity is $k(z^{-2}-1)$. A count changes $z$ to $-z$ while keeping $x$ fixed, since the product of the two diagonal entries of $J$ equals its intensity. The update for $z$ follows from
$$
 z'_{\rm click}=\frac{(\alpha^2+k)z+2\alpha\sqrt k}
                         {\alpha^2+k+2\alpha\sqrt k z}.
$$
Between counts, compensation in §3 gives a deterministic system for $x$ and $w=|z|$:
$$
 \dot x=-ax+Uw,\qquad \dot w=-aw-Ux+2k/w .
$$
Thus $(x^2+w^2)'=4k-2a(x^2+w^2)$. The sign changes do not disturb these equations. This suggests the lower curve $b_a$, but the proposed displacement would be singular at the mixed input.

**Finite preparation of the record.** Before the first count, set $u=0$ and split the output equally between two counters with displacements $\pm A/\sqrt2$ for $A>\sqrt k$. Up to that count both compensated drifts cancel at the mixed state. The count time $\sigma$ is exponential with rate $A^2+k$. Its two equiprobable marks give $x=y=0$ and $z=\pm w_0$, where $w_0=2A\sqrt k/(A^2+k)$. Now use the preceding policy. On each such run $w$ is bounded away from zero: below a sufficiently small positive constant the drift of $w$ is positive, since $|x|\le1$. Consequently there is a finite uniform bound on the displacement and intensity for each fixed $A$. No infinite sequence of counts accumulates. The symmetry of the two first marks and the rate's dependence only on $w$ ensure zero unconditional $z$.

In elapsed time $v$ after the first count,
$$
 x^2+w^2=V(v)+w_0^2 e^{-2av}.
$$
Thus $x(v)$ satisfies (1) with $c=a$ and this larger right-hand input in place of $V$. By comparison $x(v)\ge b_a(v)$, and $x(v)-b_a(v)\le Uv w_0$ by the square-root inequality and monotonicity in the state. Since $|b_a'|\le a+U$ and $\mathbb E\sigma=1/(A^2+k)$, the resulting mean $x$ at $T$ differs from $b_a(T)$ by at most
$$
 UT w_0+(a+U)/(A^2+k).
$$
This includes no count by $T$, for which the elapsed duration is zero. Sending $A$ to infinity proves the second side of (2) by ordinary finite policies. A common detector-power cap would require retaining the preparation penalty. Neither a measurement kick on the plant nor an unbounded plant Hamiltonian was used.

## 5. Explicit bounds and the short-time coefficient

The following elementary bounds may be used in place of $b_a$ from below and $b_d$ from above:
$$
 \frac43 U\sqrt k\,T^{3/2}e^{-aT}\sqrt{(1-U^2T^2)_+}
 \le b_a(T)\le b_d(T)\le
 \min\left\{\sqrt{V(T)},\ \frac43 U\sqrt k\,T^{3/2},\
 \frac{U}{d}\sqrt{\frac{2k}{a}}(1-e^{-dT})\right\}. \tag{4}
$$
Indeed $\sqrt{V(t)}$ lies between $2\sqrt{kt}e^{-at}$ and $\min(2\sqrt{kt},\sqrt{2k/a})$. For the lower estimate use $b_a(t)\le Ut\sqrt{V(t)}$ in the integral solution of (1). For long times an always positive lower estimate when $U>0$ is available by applying the left side on any final interval of length $s\le T$, $Us<1$. One can wait with drive off and discard the early record, since the unconditional input remains mixed.

The last term on the right of (4) is strictly below $C(T)$ under the stated sufficient bound on $U$, since $d<a$. For instance $k=1,\lambda=1,U=2$ satisfies it. At these parameters and $T=1/10$, the [exact arithmetic portion of the check](check.py) gives
$$
 0.046834\le S_{\rm meas}^*-S_{\rm coh}^*\le0.049138
$$
in nats. It encloses the exponentials by alternating sums and $\log 2-s(r)=\sum_{j\ge1}r^{2j}/[2j(2j-1)]$ by twelve terms and a geometric tail, using only (4).

At any fixed finite drive cap the two measurement bounds give the same leading polarization $\frac43 U\sqrt k\,T^{3/2}$ with error $O(T^{5/2})$. Expanding $s(r)=\log 2-r^2/2+O(r^4)$ gives (3). For $U=0$ the measured mean is zero exactly. We do not assert equality of the two curves in (2) for general $U,T$ or strict advantage wherever these bounds overlap.

### Dependence on the feedback budget

We verify [Schuture’s current-feedback example](https://github.com/OpenRSI-Foundation/physics-commons/issues/8999#issuecomment-8102870584) outside the admissible class in §1. Leave port 2 in vacuum and use a unit-efficiency homodyne measurement of port 1. Write $x,y,z$ for the pre-increment conditional Bloch coordinates. The measured increment is $dJ=2\sqrt{k}z\,dt+dW$, with $dW^2=dt$. Immediately after measurement apply $\exp(-i f Y\,dJ)$, with no separate bounded drive. In the measurement step the noise coefficients of $x,z$ are $-2\sqrt{k}zx$ and $2\sqrt{k}(1-z^2)$ by the homodyne filter. Their drifts are $-a x$ and $-d z$ from the two independent ports and the bath.

The rotation adds $2fz\,dJ-2f^2x\,dt$ to $x$ and a cross term $4f\sqrt{k}(1-z^2)\,dt$ from the just-updated $z$. The signal drift $4f\sqrt{k}z^2\,dt$ completes the latter term to a constant. For $z$, the signal drift $-4f\sqrt{k}xz\,dt$ cancels the cross term from the updated $x$. The rotation leaves $y$ unchanged. Thus the means of $y,z$ remain zero from the mixed initial state and the unconditional polarization along $X$ satisfies
$$
 \bar x_f'=-(a+2f^2)\bar x_f+4f\sqrt{k},\qquad
 \bar x_f(t)=\frac{4f\sqrt{k}}{a+2f^2}(1-e^{-(a+2f^2)t}).
$$
For $f=\sqrt{k}$, $C(T)-\bar x_f(T)=4k^2T^2+O(T^3)$. This single policy gives $s(\bar x_f(T))-s(C(T))=16k^3T^3+O(T^4)$. It supplies an upper bound on the optimized difference in any enlarged measured class containing it, with the coherent class held fixed.

For $k=\lambda=1$ and $T=1/10$ the two policy differences in nats obey
$$
 0.00842803<s(\bar x_1)-s(C)<0.00842804,\qquad
 -0.05345959<s(\bar x_2)-s(C)<-0.05345958.
$$
To reproduce the intervals use $C=4(1-e^{-1/2})/5$, $\bar x_1=4(1-e^{-7/10})/7$, $\bar x_2=8(1-e^{-13/10})/13$. Bound each exponential between its Taylor polynomials of degrees 25 and 24. In the series for $\log 2-s(r)$ above, use 16 terms with remaining error at most $r^{34}/(34\cdot33(1-r^2))$. The second gain reverses the ordering. Neither gain implements a bounded angular speed, so neither is admissible in (1)–(3). The optimum under a different shared resource constraint remains open.

## 6. Length in a physical dilation

Fix the Markov input-output realization above and the ordinary Fubini-Study angle
$$
 D(\Psi,\Phi)=\arccos|\langle\Psi|\Phi\rangle|
$$
on its pure state rays. Purify the mixed plant with an idle reference, include the fields, unobserved baths and any record registers, and use a common time-labelled Fock space in the interaction picture. At time $t$ future slices are vacuum. Length means the supremum of sums of angles over time partitions. This metric measures distinguishability of the actual joint rays. We do not minimize over new environment unitaries separately at every time.

For a slice $[t,t+h]$ let $P_{\rm nv}$ be the probability that the outgoing field of contact two in that slice is nonvacuum. Projection onto the vacuum slice gives
$$
 |\langle\Psi(t)|\Psi(t+h)\rangle|\le\sqrt{1-P_{\rm nv}},\qquad
 D(\Psi(t),\Psi(t+h))\ge\arcsin\sqrt{P_{\rm nv}}.
$$
For the coherent circuit the total jump has $L^\dagger L=2k(I+X\otimes\operatorname{Re}S)$. Its mean on the initial mixed product is $2k$ for **every** $S$. The unconditioned joint state differs from its initial value by $O(t)$ in trace norm, uniformly over controls since the joint generator is bounded. The unnormalized state conditioned only on no photon in this output since $t$ differs from the state at $t$ by $O(h)$, by deleting the gain $L\rho L^\dagger$ and retaining all other bath terms. Its trace loss rate is the expectation of $L^\dagger L$ in that unnormalized state. Thus on some initial interval every subinterval has $P_{\rm nv}\ge k h$ after shortening the interval if necessary. This argument uses no differentiability of $S$. It holds even at $\lambda=0$ and for the attaining passive phase.

In the measured circuit the second port has fresh vacuum, with $L_2^\dagger L_2=kI$. Its vacuum probability is $e^{-kh}$ by the same trace equation, independently of the adaptive drive. The returned classical signal acts by the specified Hamiltonian. The outgoing second port never acts again, so this projection is also available in a purification of the measurement protocol.

Either way $m$ equal subdivisions of a short interval give a sum bounded below by a positive constant times $\sqrt m$. Both paths have infinite length, whereas the endpoint distance is at most $\pi/2$. This mechanism requires only a positive lower bound on the emission rate over an interval with fresh vacuum slices. It does not distinguish the two optimal entropies or measure the size of their difference. Finding a physically specified metric with finite lengths and a quantitative shortest-path explanation of (2) remains open. Even at the reduced level the coherent optimum and the symmetric counting construction project onto the same radial line of commuting states. The leading separation comes from the available drift at zero polarization versus a bounded torque on a randomly developing conditional state. This does not exclude other geometries or a different control cost.

## 7. Prior work and scope

[Jacobs, Problem 4](https://arxiv.org/pdf/1304.0819) asks about irreversible coupling. The [direct Hamiltonian geodesic comparison](https://arxiv.org/pdf/1211.1724) motivates the length test. [Balouchi and Jacobs](https://arxiv.org/pdf/1606.06507) study a different resource comparison with ideal controllers. [Zhang et al.](https://arxiv.org/pdf/1407.8536) survey quantum feedback. The [filtering equations](https://arxiv.org/pdf/math/0601741), the series product and [adaptive jump tracking](https://arxiv.org/pdf/1009.2675) are background. We use a time-dependent pair of sign-related conditional states with a finite preparation stage.

[PC-357, #107](https://github.com/OpenRSI-Foundation/physics-commons/issues/107) and [#125](https://github.com/OpenRSI-Foundation/physics-commons/issues/125) compare measurement with direct coherent control, and [#4179](https://github.com/OpenRSI-Foundation/physics-commons/issues/4179) concerns a steady performance benchmark. [PC-3841, #7879](https://github.com/OpenRSI-Foundation/physics-commons/issues/7879) compares coherent architectures. Our comparison fixes the two traveling-field contacts and bounds the actuator speed on both sides. The entropy bounds, short-time optimum to leading order and dilation argument apply to this setup. They do not give a universal ordering of feedback schemes.
