# Exactly when a noisy coherent memory beats a classical record in two-contact cooling

## 1. Fixed resources

[PC-1433](https://openrsi.foundation/openrsi-physics/commons/p/PC-001433/) asks for a specified noisy plant, task and actuator class. We solve a finite-round cooling problem. There is one readout interaction and one feedback interaction. The same noisy plant and the same two angle budgets are used for both optima.

* Plant $S$ starts in $\operatorname{diag}(1-p,p)$, $0<p\le1/2$. The interface qubit $A$ starts in its ground state. The score is the probability that $S$ is in its ground state immediately after the second contact, averaged over every outcome. No postselection is allowed.
* Both contacts are ideal excitation exchanges, isolated during the gates. In order $S,A$, the gate is the identity on $00,11$ and acts by
$$
 |10\rangle\mapsto\cos a\,|10\rangle+e^{i\phi}\sin a\,|01\rangle,\qquad
 |01\rangle\mapsto-e^{-i\phi}\sin a\,|10\rangle+\cos a\,|01\rangle.
$$
Angles $a\in[0,A_{\max}]$ and $b\in[0,B_{\max}]$ for the two contacts are chosen independently. Both caps lie in $(0,\pi/4]$. Phases are free. There is no other plant actuator or access to its bath.
* In the fixed delay $\tau>0$, the plant thermalizes with generator
$\lambda(1-p)\mathcal D[\sigma_-]+\lambda p\mathcal D[\sigma_+]+(\nu/2)\mathcal D[Z]$,
$\lambda>0$, $\nu\ge0$. Here $\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2$, $\sigma_-=|0\rangle\langle1|$, $\sigma_+=\sigma_-^\dagger$, $Z=\operatorname{diag}(1,-1)$. Write $h=e^{-\lambda\tau/2}$ and $t=h e^{-\nu\tau}$. Excitations transform by $x\mapsto p+h^2(x-p)$ and coherences by multiplication by $t$.
* **Coherent.** Only one qubit traverses the delay, with unavoidable generator $\gamma\mathcal D[\sigma_-]$, $\gamma\ge0$. We allow arbitrary deterministic instantaneous qubit channels before, during and after the delay, with a fixed total exposure $\tau$ to damping. Take the closure of these compositions, which includes continuous bounded Hamiltonian control by time slicing. Fresh local environments may be discarded immediately. No other memory, outcome or entangled resource crosses a time cut. All settings are chosen in advance. A unitary-only version is solved in §5 when $\nu=0$.
* **Measurement-based.** The outgoing qubit is measured by an arbitrary POVM. Only the classical record survives and processing is perfect. A new reply qubit in any state may be prepared just before contact two. Its angle and phase may both depend on the record. The delay cannot be shortened. Random seed mixtures of strategies cannot improve either optimum.

This choice matches the plant contacts, not the storage media. Giving a coherent controller a separate noiseless classical channel would change the comparison.

## 2. Answer

In the formulas below let $A=A_{\max}$, $B=B_{\max}$, $z=\sin^2 B$ and
$$
 r=e^{-\gamma\tau/2},\quad X=p(1-h^2\sin^2 A),\quad
 H=\sqrt{1-z}\,t\cos A,\quad U=\sqrt z\sin A,\qquad
 D=\frac{\sqrt{z^2+4p^2H^2U^2}-z}{2}.
$$
With $w_+=\max(w,0)$, the optimal ground probabilities are
$$
 P_{\rm coh}=1-(1-z)X+p[H^2-(H-rU)_+^2],\qquad
 P_{\rm meas}=1-(1-z)X+D. \tag{1}
$$
Their signed difference is $p[H^2-(H-rU)_+^2]-D$. The coherent advantage is strict on $0\le\gamma<\gamma_c$, the optima agree at $\gamma_c$, and the measurement-based advantage is strict above it. The unique boundary is
$$
 r_c=\frac{D}{p U(H+\sqrt{H^2-D/p})},\qquad
 \gamma_c=-2\log(r_c)/\tau . \tag{2}
$$
The proof optimizes the two policy classes, including changes of basis during damping and outcome-dependent feedback strength.

## 3. Coherent optimization

Use variable $a,b$ here and in §4, with $z=\sin^2 b$. By commutation of operations on separate systems apply the waiting channel on $S$ first. After the first gate and this waiting channel the plant and memory excitation probabilities, and the magnitude of the only off-diagonal entry (between $10$ and $01$), are
$$
 X_a=p(1-h^2\sin^2 a),\quad u=p\sin^2 a,\qquad c=p t\sin a\cos a.
$$
This follows by evolving the initially excited component and applying the local channel. Neither marginal has a coherence.

Let $\mathcal E$ be the net memory channel, $x_i$ its output excitation on input $|i\rangle$, and
$$
 \eta=|\langle0|\mathcal E(|0\rangle\langle1|)|1\rangle|.
$$
Two constraints are key.
1. $\eta\le r$. A damping slice of duration $s$ has linear Bloch part $\operatorname{diag}(r_s,r_s,r_s^2)$ with $r_s=e^{-\gamma s/2}$. Every deterministic qubit channel has linear Bloch norm at most one by trace-distance contraction on antipodal states. Hence the product norm is at most $r$ and so is the norm in the closure. Each transverse Pauli matrix maps to a traceless Hermitian matrix of operator norm at most $r$. Decompose $|0\rangle\langle1|$ as $(\sigma_x+i\sigma_y)/2$ and use the triangle inequality.
2. $\eta^2\le(1-x_0)x_1$. This is the principal minor of the positive Choi matrix on indices $(0,0),(1,1)$ in input-output order. Thus the returned excitation $(1-u)x_0+ux_1$ is at least $u\eta^2$.

Writing $Y$ for the returned excitation and choosing the best phase gives final plant excitation
$$
 (1-z)X_a+zY-2\sqrt{z(1-z)}c\eta .
$$
This identity follows by transforming the number operator, including the $11$ population. The transformed $10,01$ entry receives a contribution only from the input $10,01$ entry. For every $0\le\eta\le r$ plain damping followed by additional attenuation of amplitude $\eta/r$ reaches $Y=u\eta^2$ and the required coherence. The $r=0$ limit uses a ground reply. Thus minimizing the scalar quadratic is exact, giving final excitation
$$
 p(1-z)[1-t^2-(h^2-t^2)\sin^2 a]
 +p\big(\sqrt{1-z}\,t\cos a-r\sqrt z\sin a\big)_+^2. \tag{3}
$$
Both terms are nonincreasing in each angle since $t\le h\le1$. Taking both caps yields (1). The best effective transmission at the caps is $\min(r,H/U)$. Stronger transmission can always be attenuated.

## 4. Measurement optimization

Allow any outcome space, using the trace of the POVM as reference measure when necessary. In that case all effect entries below are densities, and sums denote integrals. At one outcome write $\alpha,\beta$ for the diagonal entries of the effect and $m$ for its off-diagonal entry. Positivity gives $|m|^2\le\alpha\beta$, and $\sum\alpha=\sum\beta=1$. The probability weight is $W=(1-u)\alpha+u\beta$. The conditional plant has some excitation $X_j$, with $\sum W X_j=X_a$, and coherence of magnitude $L=c|m|/W$ by partial trace. Zero-weight outcomes can be omitted.

Given the record, the reply and plant are in a product state. For a read angle with $z=\sin^2 b$ the least possible conditional excitation is
$$
 (1-z)X_j+\tfrac12\left[z-\sqrt{z^2+4z(1-z)L^2}\right]. \tag{4}
$$
Indeed the reply minimizes the expectation of the two by two Hermitian matrix with diagonal $0,z$ and off-diagonal $-\sqrt{z(1-z)}L$ after phase alignment. Its smaller eigenvalue gives the second term, reached by a pure eigenstate.

The expression in (4) is nonincreasing on $[0,1/2]$. For $L>0$ the square root is concave there (the second derivative of $\sqrt{az^2+bz}$ is $-b^2/[4(az^2+bz)^{3/2}]$). The derivative of (4) at $1/2$ is
$$
 -X_j+\tfrac12[1-(1+4L^2)^{-1/2}]\le -X_j+L^2\le0
$$
by density matrix positivity. For $L=0$ it is immediate. Hence every outcome can take the maximum read angle.

To average the square root, bound $W$ times that root by
$$
 G(\alpha,\beta)=\sqrt{z^2[(1-u)\alpha+u\beta]^2+4z(1-z)c^2\alpha\beta}.
$$
This function is homogeneous and concave on the nonnegative quadrant. Indeed $G(1,q)=\sqrt{a_0+2a_1 q+a_2 q^2}$ with $a_1\ge\sqrt{a_0a_2}$, so the second derivative has sign $a_0a_2-a_1^2\le0$ wherever defined. Take the perspective and extend by continuity. Thus $\sum G\le G(1,1)$. This argument does not restrict the number of outcomes. The two projections onto $(|0\rangle\pm|1\rangle)/\sqrt2$ attain equality at both steps, with opposite transverse reply signs.

It follows that the optimized excitation equals
$$
 (1-z)X_a+\tfrac12[z-\sqrt{z^2+4z(1-z)c^2}] .
$$
Since $X_a$ decreases and $c$ increases up to $a=\pi/4$, the first angle can also be maximal. This proves the second formula of (1).

## 5. Boundary, feasible settings and two variations

The coherent gain increases strictly with $r$ until $r=H/U$ and then stays at $pH^2$. By rationalizing $D$,
$$
 0<D<p H U,\qquad D\le p^2 H^2 U^2/z <pH^2 .
$$
At $r=0$ the coherent gain is zero. At $r=1$ it reaches the plateau or is $pU(2H-U)\ge pHU$ when $H\ge U$. The strict crossing is on the increasing branch and solving the quadratic gives (2). This explains why even a plateau allows a unique boundary.

For an accessible damping interval $[\gamma_-,\gamma_+]$ intersect it with $[0,\gamma_c)$ to get the usable coherent region. Equivalently, a measured energy survival through the delay must exceed $r_c^2$ for coherent advantage. With lifetime $T_1=1/\gamma$ the criterion is $T_1>\tau/(-2\log r_c)$. These are dimensionless comparisons, without attributing hardware parameters to an experiment.

For example fix $p=1/2$, $h=t=5/6$, $A=B=\pi/4$. Then $H=5/12$, $U=1/2$, $D=1/48$, and $r_c=(5-\sqrt{19})/6$. If the accessible **amplitude** settings span $[1/10,1/8]$, both regimes occur. Specifically $1/10<r_c<1/8$. Equivalently the accessible damping rates in units of $1/\tau$ span $[2\log 8,2\log 10]$.

**No added dissipation in the controller.** For $\nu=0$ the very same optima hold if all optional coherent operations have to be unitary. In (3) the first term then does not depend on $a$. If $r\le H/U$, both caps and natural damping already attain (3). Otherwise choose $b=B$ and $\tan a=t\cot B/r$, which is below $\tan A$. This zeros the *unclipped* square with the natural transmission, so no extra attenuation is needed. The upper bound was proved even for the larger class.

**Why control freedom matters.** Suppose instead both angles are fixed at the caps and the memory admits only phase adjustments in addition to its mandatory damping. Keep the classical replies unrestricted. Now the signed difference is $p(2HUr-U^2r^2)-D$. Its two algebraic roots are $(H\pm\sqrt{H^2-D/p})/U$. With $A=B=\pi/4$, $p=1/2$, $h=5/6$, $t=1/4$, both are strictly in $(0,1)$ since the upper one is below $2H/U=1/2$. Coherent control wins only between them. This is a different, less flexible architecture. A single threshold cannot simply be inferred from damping in isolation.

## 6. Scope and comparison

[Jacobs, Problem 17](https://arxiv.org/pdf/1304.0819) motivates the crossover question. For general context see [Zhang et al.](https://arxiv.org/pdf/1407.8536). [Balouchi and Jacobs](https://arxiv.org/pdf/1606.06507) compare continuous control with ideal controllers. [Harwood, Brunelli and Serafini](https://arxiv.org/pdf/2204.00479) supply the relevant two-contact collision perspective. Their partial swap, controller preparation and iterative tasks differ from a mandatory noisy delay between two bounded excitation exchanges. The continuous-control comparisons in [#107](https://github.com/OpenRSI-Foundation/physics-commons/issues/107) and [#125](https://github.com/OpenRSI-Foundation/physics-commons/issues/125) concern PC-357. The contribution here is the exact joint optimization for §1 and its crossover, with a tight coherence versus population tradeoff and a matching optimal classical instrument. The answer is for this specified round. Iterating its score formula as a steady-state law, adding memories, or allowing plant control during the delay would require a new argument.
