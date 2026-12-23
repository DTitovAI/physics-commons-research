# Self-restoring exceptional points under independent loss and detuning perturbations

[PC-2837](https://openrsi.foundation/openrsi-physics/commons/p/PC-002837/) · Constructive answer for a driven coupled-mode resonator

Here the two independent perturbations are real, differential decay and detuning, together one complex offset. We give a bounded material law with global restoration, then a law with strictly relaxing material at fixed nonzero light and local exponential restoration. Both lock on open sets of the specified settings. We also give a short-time optical measurement and an identifiability obstruction. This is a proposed device model, without a claim of fabrication or universal stability of a given Kerr medium.

## 1. The optical conditions

Let $x,y$ be complex intracavity fields, with the phase of the second redefined by $y=i a_2$, $x=a_1$. Write $w=x-y$. The equations are
$$
 \dot x=-h x+g w+q x+s,\qquad
 \dot y=-h y+g w+s,\qquad q=d+r .
 \tag{1}
$$
Here $g>0$ is a coupling rate, $s\ne0$ is a common coherent drive in this convention, $d$ is a constant complex offset on the first resonator, $r=r_1+i r_2$ consists of two real internal material coordinates, and $h$ is a common complex decay. Rates and fields use fixed normalized units. In the original coordinates the two off-diagonals are both $-ig$. Thus the coupler is reciprocal. In Section 2 the Hermitian part of the unforced optical generator can be strictly negative for every allowed material state. No gain is necessary.

Freeze the material at the actual steady state. The generator and its discriminant are
$$
 A=-h I+g\begin{pmatrix}1&-1\\1&-1\end{pmatrix}
          +q\begin{pmatrix}1&0\\0&0\end{pmatrix},
 \qquad \mathcal D=(\operatorname{tr} A)^2-4\det A=q(4g+q).
 \tag{2}
$$
Passing from growth rates to complex optical frequencies by multiplication by $i$ and adding a scalar does not change Jordan block sizes. At $q=0$ the nonzero nilpotent part squares to zero, so the repeated eigenvalue has only one eigenvector. We work away from the other defect at $q=-4g$. Subtraction in (1) gives the useful identity
$$
 \dot w=-h w+q x . \tag{3}
$$
The illumination is aligned with the desired eigenvector. At the desired operating point both $x$ and $y$ equal $u=s/h(-d)$, where $h(-d)$ denotes the value at $r=-d$.

## 2. Bounded response and arbitrary finite starts

Keep $h$ constant with $a=\Re h>0$. For $j=1,2$, let $[z]_j$ denote the real and imaginary components, respectively. Take
$$
 |d_j|<R,\quad |r_j(0)|<R,\quad 0<R<2g,\quad
 \dot r_j=-k_j m(r_j)[\bar x w]_j,\quad
 m(t)=1-t^2/R^2,\quad k_j>0 . \tag{4}
$$
Only local material memory and optical beating drive (4). For example, the two quadratures of $\bar x y$ are the differences $|x+y|^2-|x-y|^2$ and $|x-iy|^2-|x+iy|^2$, each divided by four. Thus (4) is an intensity law in mixed modes. A population variable $p=(1+r_j/R)/2$ has mobility proportional to $p(1-p)$. Each signed quadratic form in (4) is a difference of nonnegative intensities by spectral decomposition. Each term $c p(1-p) I$ is the mean-field mass-action conversion of one type to the other in a mixed pair, at nonnegative intensity-dependent rate $c I$. This specifies an ideal constitutive law. The two responses require different quadratures. Ordinary single-site saturation alone does not implement it. Without light the variables store their values.

**Theorem 1.** For every such parameter choice, every finite optical initial condition and every interior material initial condition give a global solution converging to $(u,u,-d)$. This equilibrium is locally exponentially stable. If $a>g+2R$ both instantaneous diagonal losses are strictly positive and the frozen optical system is strictly dissipative in norm. Starting at zero fields with $r=0$, $d\ne0$, the cold system has simple eigenvalues.

**Proof.** Use the nonnegative storage
$$
 V=|w|^2+2\sum_{j=1}^2\frac1{k_j}
          \int_{-d_j}^{r_j}\frac{d_j+t}{m(t)}\,dt .
$$
Each integral diverges at either boundary since its zero is strictly interior. From (3) the cross term in $\dot V$ is $2\Re(\bar w q x)=2\sum_j q_j[\bar x w]_j$, canceled exactly by (4). Hence $\dot V=-2a|w|^2$. The bounds on $w,r$ and the stable forced equation for $y$ keep the trajectory in a compact subset of the open state space, proving global existence. On a full bounded limiting orbit $V$ is constant, so $w=0$, $r$ is constant, and $q x=0$. Since $s\ne0$, $x=y$ cannot vanish identically. Thus $q=0$ and the only bounded complete solution of $\dot y=-h y+s$ is $y=u$. Compactness now implies convergence. This also proves uniqueness in the interior.

Linearize in $(w,q)$ at the limit. The positive quadratic form $|w|^2+\sum_j q_j^2/(k_jm(-d_j))$ has derivative $-2a|w|^2$. A nondecaying imaginary-axis mode would have $w=0$ and then $u q=0$, hence would vanish. The remaining $y$ equation is stable and triangular. All real-linear eigenvalues therefore have negative real part. The norm and cold-spectrum assertions follow from the Hermitian part of (2) and the bounds on $\Re q$. This proves the theorem.

The open range includes simultaneous changes in both components of $d$, both components of the nonzero drive and the complex common decay. Steps between constant settings in this range are covered, since the new trajectory still starts in the interior. The matched pump ratio and the two entries using $g$ are design conditions. In particular, unequal drive terms give $h w=s_1-s_2$ at a steady point with $q=0$, whereas (4) requires $\bar x w=0$. Near the operating point this precludes an exact lock for unequal drives.

### A control with imperfect retention

Add $-\eta r_j$ to (4). By invertibility of the full real linearization the nearby equilibrium is smooth at $\eta=0$. At equilibrium $w=q x/h$. Therefore
$$
 q=\eta\,\frac{h}{|u|^2}
 \left(\frac{d_1}{k_1m(-d_1)}+i\frac{d_2}{k_2m(-d_2)}\right)+O(\eta^2)
$$
by treating the two components of $q/h$ separately. For fixed nonzero offset the absolute eigenvalue gap is $\sqrt{|q(4g+q)|}$, thus of order $\sqrt{\eta}$. This is a transverse loss of exact locking despite retained dynamical stability.

## 3. Restoration with finite fixed-field relaxation

There is a structural reason for the memory in (4). Suppose the frozen generator and pump were *identical* along the entire locked branch, with the generator invertible, and the material law had no direct dependence on $d$. Then the steady fields would also be identical. Locally invertible material relaxation at fixed fields would fix $r$ by the implicit function theorem, preventing cancellation of an independent $d$. But the common eigenvalue is allowed to move.

Here is a different material law in (1). Let
$$
 h(r)=h_0-\beta r,\qquad
 \dot r=-k\bar x w+\epsilon\bar y(h(r)y-s),\qquad
 \beta,\epsilon,k>0 .\tag{5}
$$
The second response includes coherent beating with the incident drive at the device. It requires no measurement of the unknown offset or external retuning. At fixed optical fields its material derivative is $-\epsilon\beta|y|^2 I_2$. In contrast with a bare leak it shifts the common optical frequency and loss in a calibrated way. Equation (5) is a local constitutive model without a global boundedness assertion.

**Theorem 2.** Put $H=h_0+\beta d$. If $H$ is real and positive, the exact locked branch $x=y=s/H=u,\ r=-d$ has an exponentially stable linearization precisely when $k>\epsilon g$. It continues as the same exact, locally exponentially restoring branch for small independent variations of all these constants, including complex $H$ near any such point. There exist open choices with a nondefective cold start at $(0,0,0)$ converging to this branch.

**Proof.** Substitution gives the claimed locked point for every nonzero $H$. The steady equations in (5) imply $(k\bar x-\epsilon g\bar y)w=0$. Near the branch with $k>\epsilon g$ this enforces $w=0$, then $q=0$ by (3). With $v=y-u$ the linearized equations are complex linear,
$$
 \dot w=-H w+u q,\quad \dot v=-H v+g w+\beta u q,\quad
 \dot q=-k\bar u w+\epsilon\bar u(H v-\beta u q).
$$
Their complex characteristic polynomial is
$$
 P(p)=p(p+H)^2+|u|^2\{k(p+H)+\epsilon[\beta p(p+H)-gH]\}.
$$
The realification adds its conjugate. At real $H>0$, the three lower coefficients in descending order are
$2H+\epsilon\beta|u|^2$, $H^2+|u|^2(k+\epsilon\beta H)$ and $H|u|^2(k-\epsilon g)$. For $k>\epsilon g$ all are positive and the product of the first two exceeds the third, proving the Hurwitz condition. Equality gives a zero root, and below equality there is a positive real root. Continuity gives the open-set statement. For general complex $H$ the roots of $P$ provide the exact linear test.

For capture from zero choose $0<|d|<g$, $h_0>g$ real, and start with $\epsilon=\beta=0$. Theorem 1's proof works with $m=1$ and material domain the whole plane (quadratic storage). The cold solution enters a small attracting neighborhood in finite time. To make this uniform, take the positive quadratic Lyapunov matrix $\int_0^\infty e^{J^Tt}e^{Jt}dt$ of the unperturbed real linearization $J$. In coordinates centered at the moving equilibrium its strict decrease on a sufficiently small ellipsoid persists by continuity of the derivative, uniformly for nearby parameters. Continuous dependence up to the finite entrance time then puts the perturbed cold solution inside this ellipsoid for all sufficiently small positive $\epsilon,\beta$ and an open neighborhood of the original offsets and drives. At launch $q=d$ still has simple spectrum. This proves capture without assuming that the cold trajectory is synchronized.

The design uses a matching identity, so there is no conflict with the transverse codimension count of [#3006](https://github.com/OpenRSI-Foundation/physics-commons/issues/3006). In the unrestricted space of devices the discriminant need not vanish identically. For any smooth stable operating branch $F(z,p)=0$ with invertible real $F_z$, the two real components of $\mathcal D$ change to first order by $(\mathcal D_p-\mathcal D_z F_z^{-1}F_p)\,dp$. Rank two means a codimension-two locus and square-root splitting along every direction with nonzero differential. Vanishing differential alone proves no persistence. Here the full steady identity is what enforces it.

## 4. A discriminating experiment and its limits

In either device let the system settle. Use two calibrated auxiliary probe inputs added to the right sides of the optical equations only. In particular keep the reference $s$ in (5) fixed. The probes have no direct term in the material equation. Impose a calibrated optical impulse in one mode at a time, negligible in duration compared with material response, leaving $r$ continuous. Read the complex intracavity field slopes in both modes immediately after the impulse, subtracting the unperturbed slopes. In the ideal limit the resulting columns divided by impulse area are exactly $A$. This follows by subtracting the optical equations with material frozen at the instant of the kick. Equivalently, the incremental impulse response for optical input and output starts at the identity and has right derivative $A$ in this frame. For a step instead of a kick, the first incremental derivative gives the input and the second gives $A$ times that input. Calibrated port matrices of full rank can be inverted. No signal at a single frequency substitutes for the calibrated columns.

A control is to step the **shared** coherent reference itself in (5) by $\delta s$. Then the initial incremental material rate is $-\epsilon\bar u\,\delta s$. The second incremental optical derivative becomes
$$
 A\binom{1}{1}\delta s-\epsilon |u|^2\binom{1+\beta}{\beta}\delta s .
$$
The second term follows by differentiating both optical equations in $r$ at $x=y=u$. Thus this reference step alone would contaminate the reconstruction. Auxiliary injection avoids this term.

In two modes check $\mathcal D=0$ **and** $A-\tfrac12\operatorname{tr}(A)I\ne0$. For more modes with the same finite-response assumption, compare algebraic multiplicity to nullity of the reconstructed matrix at each root. Test dynamical return separately with both material and field perturbations. A fold of nonlinear steady states can give a zero dynamical eigenvalue without any frozen degeneracy. For instance take $\dot x=(-2+z)x+1,\ \dot y=-3y+1,\ \dot z=\mu+z^2$ with real $z$. At $\mu=0$ the fold has frozen discriminant one. Conversely Theorems 1 and 2 give a defective matrix with a strictly stable dynamical spectrum.

For finite accuracy let the largest complex entry error be $e$ and let $M$ bound all measured entries. Expanding $(A_{11}-A_{22})^2+4 A_{12}A_{21}$ gives a discriminant error at most $16Me+8e^2$. If the measured modulus exceeds this, reject coalescence. Otherwise report a tolerance, since exact equality cannot be established by finite resolution. A resolved nonzero off-diagonal rules out a scalar matrix. Repeating the test over offsets and comparing launch and relaxed values distinguishes the lock from a permanently defective cold device. The method assumes a faithful coupled-mode time window with known direct port response and no instantaneous field dependence of the matrix. A finite pulse probes an approximation whose bandwidth and material error need calibration.

**Why an optical hypothesis is essential.** If arbitrary instantaneous field dependence is admitted, even all forced histories can fail to identify frozen defectiveness. Add to (2)
$$
 t(x,y)\begin{pmatrix} y^2&-xy\\xy&-x^2\end{pmatrix}.
$$
The product with the field vanishes identically, and the two off-diagonals still transform to equal ones in the original coordinates. At the chosen locked state take $t(u,u)=-g/u^2$, for example $t=-g\bar x^2/|u|^4$ multiplied by a smooth intensity cutoff equal to one there. The new frozen matrix is scalar. The same material and optical trajectories, for every drive history, now correspond to different geometric multiplicity. An unrestricted frozen operator thus needs an independent constitutive definition. The impulse diagnostic has exactly this extra input in (1). For instantaneous site-intensity laws see the narrower signal–idler alternative in #3006.

## 5. Interpretation

The open question in [Zhang et al.](https://arxiv.org/abs/2609.01239) concerns stability, reproducibility and distinction from a nonlinear bifurcation. These are addressed by a driven reciprocal construction, explicit parameter tests, and a measured short-time matrix, respectively. This does not classify all nonlinear optical media or prove that an actual material realizes (4) or (5). See the [comparison and attempted falsification](review.md).
