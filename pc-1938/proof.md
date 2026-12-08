# Two geometry-independent bounds from Maxwell field constraints

**PC-1938.** The first relaxation combines dissipated power with the equation for the difference of two scattering fields. The second uses the same inverse permittivity in variational inequalities at four Bloch vectors. Both allow arbitrary measurable layouts in the specified classes. Neither calculation searches a family of candidate shapes.

* For a passive, absorbing monochromatic Kerr law in three space dimensions there is an explicit **strictly positive input power floor** for coexistence of distinct steady solutions. In the example below the floor exceeds $1/2000$ in the stated units.
* For simple cubic, scalar, lossless dielectric media with constant permeability there is **no complete band 2–3 gap** at permittivity contrast at most $201/50=4.02$. The fractional gap is at most $2\%$ at contrast at most $4.2$, and at most $10\%$ at contrast at most five. Frequencies, not squared frequencies, enter the fractional gap.

These are necessary conditions. No layout attaining either bound is asserted.

## I. Nonlinear steady scattering

### Setting and bound

Use $e^{-ikt}$, $k>0$, and $c_{\rm vac}=\epsilon_0=\mu_0=1$. Fix a regular free incident field in one finite-incoming-power channel, scaled in amplitude, with outgoing scattered field. For example take the regular superposition of the incoming and outgoing parts of one spherical multipole, normalized by its incoming flux. The total time-averaged incident inward power is $P_{\rm in}$, measured by the incoming component at infinity. The result is uniform in the incident channel.

The material occupies any measurable subset $\Omega$ of a region of diameter at most $D>0$ and volume at most $V>0$. Outside is vacuum. Inside, take the specified local phasor law

$$
p(E)=\chi E+\gamma N(E),\qquad N(E)=|E|^2 E,\quad
\chi=u+i\eta,\quad \gamma=a+i\beta,\qquad u\ge0,\quad \eta,a,\beta>0 .
$$

Here $p$ is electric polarization, $|E|^2=E^\dagger E$ and the permeability is one. Consider outgoing scattering solutions of $\mathrm{curl}\,\mathrm{curl}\,E-k^2 E=k^2 p(E)$ with polarization extended by zero. Require $E|_\Omega\in L^6$ so that $p(E)\in L^2$, which includes bounded internal fields. We work with the monochromatic model itself. No reduction from an all-harmonic evolution or assertion for zero nonlinear absorption is made.

If $\beta\ge a/\sqrt3$ there cannot be two such solutions at the same drive. Otherwise define

$$
\begin{aligned}
A&=a-\beta/\sqrt3,\qquad b=(a/\sqrt3-\beta)/\eta,\\
C_0&=k^2(3/2+kD/3)/(4\pi),\quad K=C_0\sqrt{4\pi D},\quad B=2\pi D^2 C_0,\quad U=225+B,\\
\alpha&=\eta/|\chi|^2,\quad M=|\chi|^{-1}+1+B,\quad \tau=\alpha/M^2,\\
\rho&=\sqrt{1-\alpha^2/M^2},\qquad b_0=1+\tau(|\chi|^{-1}+U).
\end{aligned}
$$

For every integer $n\ge0$, coexistence of two distinct steady solutions at the same input implies

$$
\boxed{\displaystyle
P_{\rm in}\ \ge\ \frac{k\beta}{2}
\left(\frac{[\sqrt{A/K}-|\chi| V^{1/4}\rho^n\sqrt b]_+}
{3|\gamma|(1+\tau U\sum_{j=0}^{n-1} b_0^j)}\right)^4 .}
$$

Here $[x]_+=\max(x,0)$ and the empty sum is zero. The numerator is positive at some finite $n$ since $0\le\rho<1$. The result applies in particular to two stable steady responses since it precludes even two distinct solutions below the bound. Stability, existence of a branch and sharpness are separate questions.

### Green operator estimates

All unspecified norms and integrals are on $\Omega$. Let $G$ be the free electric Green operator on polarization, with zero extension followed by restriction. With $r=|x|$ and $g_k=e^{ikr}/(4\pi r)$,

$$
G=(k^2 I+\nabla\nabla)g_k*=-Q+R .
$$

Here $Q$ is the compression of the whole-space longitudinal orthogonal projection, since $\nabla\nabla g_0*$ has multiplier $-\xi\xi^T/|\xi|^2$. This retains the distributional term at the origin. Thus $0\le Q\le I$ on $L^2$. The outgoing sign gives $\operatorname{Im}\int (Gp)^\dagger p\le0$. For instance, $\operatorname{Im}g_k=k(16\pi^2)^{-1}\int_{S^2}e^{ik\theta\cdot x}d\theta$, and applying $k^2 I+\nabla\nabla$ produces the nonnegative transverse projector times $k^2$ in the form $\int p^\dagger Gp$.

On $0<r\le D$, the matrix norm of the kernel of $R$ is at most $C_0/r$. Indeed

$$
g_k-g_0=\frac{ik}{4\pi}\int_0^1 e^{ikrt}dt .
$$

Its Hessian has radial eigenvalue bounded in modulus by $k^3/(12\pi)$ and tangential eigenvalues bounded by $k^2/(8\pi r)$. Its bounded first derivative contributes no point mass. Adding $k^2 g_k I$ proves the estimate. Young's inequality with the $L^2$ and $L^1$ norms of $C_0/r$ truncated to the radius $D$ ball yields

$$
\|R\|_{4/3\to4}\le K,\qquad
\|R\|_{p\to p}\le B\quad(p=2,\ 4/3).
$$

For completeness $\|Q\|_{4/3\to4/3}\le225$ suffices. For real functions the one-dimensional Hilbert transform satisfies $(Hf)^2=f^2+2H(fHf)$ by the one-sided Fourier support of $(f+iHf)^2$. Its $L^2$ isometry then gives $\|Hf\|_4^2\le\|f\|_4^2+2\|f\|_4\|Hf\|_4$. First use smooth rapidly decaying functions and extend by density. Splitting real and imaginary parts gives complex norm below five on $L^4$, hence also on $L^{4/3}$ by duality. The same bound holds for a directional Hilbert transform $H_\theta$ by Fubini. Each Riesz multiplier $-i\xi_j/|\xi|$ is the average $2\mathbb E_\theta\theta_j H_\theta$ by rotation invariance and $\mathbb E|\theta_j|=1/2$ in dimension three. Its norm is at most five. Summing the norms of the nine products in the vector projection gives the stated crude constant. Extension by zero and restriction are contractions.

### Two-field power argument

Poynting balance bounds material absorption by incoming power, since outgoing power is nonnegative. Set $P=2P_{\rm in}/k$. For either solution

$$
\int \eta|E_j|^2+\beta |E_j|^4\le P .
$$

For the same incident field, write $e=E_1-E_2,\ f=N(E_1)-N(E_2)$ and $p=\chi e+\gamma f$. Outgoing uniqueness for the free volume source gives $e=Gp$. If $e$ vanishes in the material the global fields agree, so for different solutions $Y=\operatorname{Re}\int e^\dagger f>0$. In detail, with $S=|E_1|^2+|E_2|^2$ the pointwise identities and inequalities are

$$
\begin{aligned}
\operatorname{Re}(e^\dagger f)&=\tfrac12 S|e|^2+\tfrac12(|E_1|^2-|E_2|^2)^2,\\
|\operatorname{Im}(e^\dagger f)|&\le \operatorname{Re}(e^\dagger f)/\sqrt3,\qquad
|f|\le \tfrac32 S|e|.
\end{aligned}
$$

For the second line integrate the real derivative $DN(z)e=|z|^2e+2\operatorname{Re}(z^\dagger e)z$ along the segment. If $z^\dagger e=r+is$, the imaginary part in absolute value is $2|rs|$ while the real part is at least $3r^2+s^2$. Use $2\sqrt3|rs|\le3r^2+s^2$. The derivative norm is at most $3|z|^2$ and convexity bounds the segment average of $|z|^2$ by $S/2$. Hölder therefore gives

$$
\|f\|_{4/3}\le\tfrac32\|\sqrt S\|_4\|\sqrt S\,e\|_2
\le3(P/\beta)^{1/4}\sqrt Y .
$$

The imaginary part of $\int e^\dagger p$ is at most zero by radiation and at least $\eta\|e\|_2^2+(\beta-a/\sqrt3)Y$. This proves uniqueness in the first case. In the second,

$$
\|e\|_2^2\le bY,\qquad
AY\le\operatorname{Re}\int e^\dagger p\le K\|p\|_{4/3}^2 .
$$

The lower estimate uses $u\ge0$ and the sector inequality. The upper estimate drops the nonpositive $-Q$ quadratic form and uses the weak kernel estimate.

It remains to handle the linear term in $p$ for large designs. On internal fields put $T=i(\chi^{-1}I-G)$, $J=I-\tau T$. Radiation implies $\operatorname{Re}\langle z,Tz\rangle\ge\alpha\|z\|_2^2$. Since $\|T\|_{2\to2}\le M$, expansion of $\|Jz\|_2^2$ gives $\|J\|_{2\to2}\le\rho$. Also $\|J\|_{4/3\to4/3}\le b_0$. The difference equation says $Te=i\gamma Gf/\chi$. Use the finite identity

$$
e=J^n e+\tau\sum_{j=0}^{n-1}J^jTe .
$$

In the first term use $L^2$ contraction and $\|z\|_{4/3}\le V^{1/4}\|z\|_2$. In the sum use the $L^{4/3}$ bounds. Substituting into $\sqrt{AY/K}\le\|p\|_{4/3}\le|\chi|\|e\|_{4/3}+|\gamma|\|f\|_{4/3}$ and dividing by $\sqrt Y$ proves the displayed power bound. No $L^{4/3}$ inverse estimate or field enhancement cutoff is needed.

**Example.** Take $k=D=V=1$, $\chi=(1+i)/10$ and $\gamma=1+i/10$. Already $n=0$ gives $\sqrt{A/K}>1.30$, $|\chi|\sqrt b<0.32$ and $3|\gamma|<3.03$. Thus $P_{\rm in}>(0.98/3.03)^4/20>1/2000$ in these normalized units. This is a power floor for the specified drive normalization, not a watt value.
## II. A full-vector bandgap bound

### Geometry, bands and common design variable

Use the unit simple cubic cell, permeability one and a real, scalar, periodic, measurable dielectric with $0<\epsilon_{\min}\le\epsilon\le\epsilon_{\max}$. Fix a contrast cap $1+c$ with $c>0$ and $\epsilon_{\max}/\epsilon_{\min}\le1+c$. Write

$$
a(x)=\epsilon_{\max}/\epsilon(x)=1+c\,g(x),\qquad
0\le g\le1,\qquad f=\int_{[0,1]^3}g .
$$

These variables are local to Part II. This includes all layouts of the two constituents with no prescribed filling fraction, as well as intermediate values. Count both polarizations with multiplicity. Frequencies below are in units $\pi/\sqrt{\epsilon_{\max}}$. Let $L=\sup_k\omega_2(k)$, $U=\inf_k\omega_3(k)$ over the whole Brillouin zone, and $h_{\rm gap}=[2(U-L)/(U+L)]_+$. Limits at zero Bloch vector can be used. Only nonzero vectors enter the bounds.

In the source-free magnetic formulation, $\mathrm{curl}(\epsilon^{-1}\mathrm{curl}\,H)=\omega_{\rm phys}^2 H$ with divergence-free $H$. For fixed nonzero $k$ in the zone, set $z=\mathrm{curl}\,H$. Both fields are quasiperiodic. The Fourier coefficient $z_n$ is transverse to $q_n=k+2\pi n$. Curl is a bijection from the transverse form domain to transverse $L^2$ fields since $i q_n\times$ squares to $|q_n|^2$ on that plane. The energy quotient for the dimensionless squared frequencies is

$$
\mathcal R_k(z)=
\frac{\int a|z|^2}{\sum_n \pi^2 |z_n|^2/|q_n|^2} .
$$

The denominator defines an injective compact positive form relative to the numerator. Thus min-max applies. Transversality enters both estimates below.

### Face centers, with transverse correctors

**Claim.** For $c\ge3$ one has

$$
U^2\le T,\qquad T=\max\{3,1+cA(f)\},\qquad A(f)=0.96 f+0.1384 .
$$

We first derive the trial matrices. Positions are in shifted angular coordinates $\theta_j=2\pi x_j-\varphi_j$, with phases to be chosen. Write $g_n=\int g\,e^{-i n\cdot\theta}$ so that $g_n=e^{i n\cdot\varphi}\widehat g(n)$. At $X_i=\pi e_i$ the first four trial waves are

$$
z=\sum_{\sigma=\pm1} e^{i\sigma\theta_i/2} v_\sigma,\qquad v_\sigma\perp e_i .
$$

Already on this space $\mathcal R_{X_i}\le 1+c(f+|\widehat g(e_i)|)$, since the two polarization matrices each have diagonal $1+cf$ and off-diagonal $c g_{e_i}$. If any $|\widehat g(e_i)|\le A(f)-f$ we are done. Henceforth assume all three exceed $A(f)-f\ge0.0984$.

For each $v_\sigma$ add the following waves to an auxiliary field $w$, with wave $q$ denoting the factor $e^{i q\cdot\theta/2}$ and with $P_q=I-qq^T/|q|^2$.

* At $q=3\sigma e_i$ use coefficient $v_\sigma$.
* At $q=\sigma e_i+2\tau e_j$, $j\ne i,\ \tau=\pm1$, use $P_q v_\sigma$.

Take the corrected trial field $z-tw$, $t=2/25$. These are transverse and independent because projection to the first shell recovers $z$. If $l\ne i$ labels a polarization $e_l$, put $p_{lj}=1/5$ for $l=j$ and one otherwise. On the transverse coordinate plane, $P_q$ in the second bullet compresses to a diagonal matrix with entries $p_{lj}$. The squared norms of $w$ on the length-squared nine and five shells are therefore $\|z\|^2$ and $(12/5)\|z\|^2$.

Subtract $T$ times the quotient denominator from its numerator, evaluate on $z-tw$, then divide by $c$. Low and added waves are orthogonal for the constant coefficient terms. The quadratic term in $w$ is bounded above by $t^2 L_0\|z\|^2$, using $a\le1+c$, $T\ge3$ and $c\ge3$, where

$$
L_0=\left(1+\frac{1-3/9}{3}\right)+\frac{12}{5}\left(1+\frac{1-3/5}{3}\right),\qquad
t^2 L_0=\frac{3548}{140625}.
$$

Keep the cross term $-2t\operatorname{Re}\int w^\dagger g z$ exactly. The resulting upper form is the direct sum, over $l\ne i$, of two-by-two Hermitian matrices with equal diagonal and upper off-diagonal

$$
\begin{aligned}
a_{il}&=f-(T-1)/c+t^2 L_0-2t r_{il},\\
b_{il}&=g_{e_i}-2t h_{il},\\
r_{il}&=\operatorname{Re}g_{e_i}+2\sum_{j\ne i}p_{lj}\operatorname{Re}g_{e_j},\\
h_{il}&=g_{2e_i}+\sum_{j\ne i}p_{lj}(g_{e_i+e_j}+g_{e_i-e_j}).
\end{aligned}
$$

Indeed in a matrix entry a pair of waves $q,q'$ contributes $g_{(q-q')/2}$ times the inner product of their coefficients. Equal signs give the shifts $\pm e_i,\pm e_j$ and opposite signs give $2e_i,e_i\pm e_j$ in the upper entry. In particular the correction does not require reflection symmetry of the layout.

**Choice of phases.** For each $i$ select $l_i=i+1$ cyclically, with $l_3=1$. We shall make the three $b_{i l_i}$ real positive simultaneously. Write $b_{i l_i}=e^{i\varphi_i}(\widehat g(e_i)-E_i(\varphi))$. The five frequencies occurring in $h_{i l_i}$ are distinct up to sign and different from the first harmonics. Parseval and $0\le g\le1$ give

$$
|E_i|\le 2t\sqrt{\frac{77}{25}
\left(\frac18-3(0.0984)^2\right)}<0.0984.
$$

In fact the squared coefficient weights sum to $1+2(1+1/25)$ and one representative per conjugate pair has squared sum at most $f(1-f)/2\le1/8$ before subtracting the first harmonics.

For each $i$ fix $\alpha_i=\arg \widehat g(e_i)$. On the product of intervals $-\alpha_i+[-\pi/2,\pi/2]$ use the continuous map with components

$$
-\alpha_i-\arg\big(1-E_i(\varphi)/\widehat g(e_i)\big).
$$

The arguments use the right half-plane. The map sends the box into its interior, so Brouwer's theorem gives a fixed point. There $b_{i l_i}>0$ and $\operatorname{Re} g_{e_i}>0$. For **both** polarizations $a_{il}\le f-A(f)+t^2L_0<0$. Thus the smaller eigenvalue in each polarization is negative.

It remains to make one of the three selected larger eigenvalues nonpositive. Average $a_{i l_i}+\operatorname{Re} b_{i l_i}$ over $i$. Put $C_i=\cos\theta_i$, $S=\sum C_i$ and

$$
H_*=\sum_i\cos(2\theta_i)+\frac{12}{5}\sum_{i<j}C_i C_j
=\frac65 S^2+\frac45\sum_i C_i^2-3,\qquad
Y_*=\frac{(57/125)S-(4/25)H_*}{3}.
$$

The column sums of the weights in $r$ are $17/5$. For a pair of distinct axes the two directed weights in $h$ sum to $6/5$, and $\cos(\theta_i+\theta_j)+\cos(\theta_i-\theta_j)=2 C_i C_j$. This gives the average upper bound

$$
f-A(f)+t^2L_0+\int gY_*
\le 0.96 f-A(f)+t^2L_0+\mathbb E(Y_*+1/25)_+<0 .
$$

The last expectation is below $0.113$ by the rigorous quadrature below. The angles are independent uniform under cell integration for **every** fixed phase shift, including the one just selected. Thus for some face at least three eigenvalues of the four-dimensional upper form are nonpositive. The corresponding three-dimensional corrected trial space has quotient at most $T$. This proves the claim.

### Lower estimate at a corner

At $R=(\pi,\pi,\pi)$ let $P$ project onto the eight waves with $q_n/\pi=(\pm1,\pm1,\pm1)$, componentwise. All remaining squared lengths in these units are at least eleven. In particular $L^2\ge3$. To certify $L^2\ge3(1+x)$ for $x\ge0$, set $d=(8-3x)/11>0$. It suffices to show

$$
\int(d+cg)|z|^2\ge(d+x)\|Pz\|_2^2 .
$$

Indeed multiplying the quotient denominator by $3(1+x)$ costs at most $(1+x)$ on the first shell and $1-d$ on its complement. The inequality bounds even the first squared frequency at $R$ from below.

For a unit **transverse** vector-valued polynomial $\psi$ on that shell we will use

$$
\int g|\psi|^2\ge\frac65 f-\int(6/5-|\psi|^2)_+\ge\frac65 f-0.62=:\ell .
$$

**Transverse restriction.** Write $\psi=\sum_{q\in\{\pm1\}^3} v_q e^{i\pi q\cdot x}$, $\sum |v_q|^2=1$, $q\cdot v_q=0$. The marginal of $|\psi|^2$ in coordinate $i$, after averaging the other two coordinates, is a sinusoid of mean one and amplitude

$$
m_i=2\left|\sum_{q_i=+1}v_q^\dagger v_{q^{(i)}}\right|,
$$

where $q^{(i)}$ flips sign $i$. Translating the three coordinates independently makes the three sums nonnegative real. Then $\sum m_i$ is the quadratic form of the cube adjacency operator (sum of the three flips).

Transform $u_q=\operatorname{diag}(q)v_q$. Every $u_q$ lies in the same plane $\sum_j u_{q,j}=0$. Each flip now multiplies the vector by $I-2e_i e_i^T$. Expanding functions on the sign cube in the eight orthonormal characters $2^{-3/2}\prod_{i\in J}q_i$ diagonalizes the flips with signs $\eta_i=\pm1$. On each character the form is the compression to that plane of

$$
\left(\sum_i\eta_i\right)I-2\operatorname{diag}(\eta_1,\eta_2,\eta_3).
$$

For all equal signs this is $\pm I$. Up to permutations and an overall sign, the mixed case is $\operatorname{diag}(-1,-1,3)$ with plane compression eigenvalues $-1,5/3$, using $(1,-1,0)$ and $(1,1,-2)$. Consequently $\sum m_i\le5/3$ and some $m_i\le5/9$.

**Convex comparison.** Leave that coordinate for last. Holding two coordinates fixed, the dependence on the other is, up to a scalar phase, $a_0+e^{i\theta}b_0$ for two vectors. Its squared norm has the form $m+r\cos(\theta+\theta_0)$ with $m=|a_0|^2+|b_0|^2$ and $0\le r\le m$. For any convex function the angular average is even and convex in $r$, hence nondecreasing on $r\ge0$. We can upper-bound it by replacing $r$ by $m$. The remaining $m$ is the squared norm of the concatenated vector of coefficients and the averaged function of $m$ stays convex. Repeat for a second coordinate. The last squared norm is exactly the one-coordinate marginal above, so increase its amplitude only to $5/9$. Starting from $t\mapsto(6/5-t)_+$ proves

$$
\int(6/5-|\psi|^2)_+\le
\mathbb E\left(6/5-(1-\tfrac59 C_1)(1-C_2)(1-C_3)\right)_+<0.62 .
$$

Here we have relabeled the independent angles and used their reflection symmetry. The projection $P$ preserves transversality, so the supremum over unit transverse $\psi$ on the first shell indeed computes $\|Pz\|_2$ when paired with transverse $z$.

When $\ell\ge0$, the chord bound for the convex function $y\mapsto1/(d+cy)$ on $[0,1]$ gives

$$
\int\frac{|\psi|^2}{d+cg}\le\frac1d\left(1-\frac{c\ell}{d+c}\right).
$$

Apply weighted Cauchy-Schwarz to $\langle\psi,z\rangle$ and take the supremum over such unit $\psi$. The desired corner inequality follows whenever

$$
c d\ell-x\big(d+c(1-\ell)\big)\ge0 .
$$

This step keeps all higher waves through their total energy. Simply projecting the eigenproblem to the eight waves would not provide the needed lower bound.

### Excluding a larger full gap

For a proposed fractional cap $h$, put

$$
R_h=\left(\frac{2+h}{2-h}\right)^2,\qquad
x(f)=\frac{1+cA(f)}{3R_h}-1 .
$$

If $x(f)\le0$ then $T\le 3 R_h$ and the free lower estimate $L^2\ge3$ suffices. Otherwise the corner estimate gives $U^2/L^2\le R_h$, hence $h_{\rm gap}\le h$, once its hypotheses are checked. For each pair below $x(31/60)<0$, $x$ is increasing and $d(1)>0$. The residual $c d\ell-x(d+c(1-\ell))$ is a quadratic in $f$, with positive leading coefficient. Its minima over the entire real line, respectively, are

$$
\begin{aligned}
(c,h)=(151/50,0) &: \quad 16145947/7089843750>0,\\
(c,h)=(16/5,1/50) &: \quad 124294083/43676171875>0,\\
(c,h)=(4,1/10) &: \quad 4972919/2460046875>0 .
\end{aligned}
$$

The [checker for the arithmetic](verify.py) computes the three coefficients from values at $0,1,-1$ and tests the minima exactly. Thus the cases cover all $f\in[0,1]$. The same inequality also gives a necessary refractive-index contrast strictly above $\sqrt{4.02}>2$ for any such positive gap, related to [PC-1936](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1936). By comparison, using only $1\le a\le1+c$ at these points gives $U^2\le1+c$ and $L^2\ge3$, excluding a gap only through contrast three. This is a baseline calculation, not a claim about the best published threshold.

### Rigorous integral bounds

Use independent angles uniform on $[0,\pi]$ by reflection and normalized composite trapezoid averages on $n=128$ equal subintervals in each variable. Holding two variables fixed, each integrand $F$ has $F(t)+Bt^2/2$ convex with the following choices of $B$.

* For the face integrand take $B=1$. The smooth branch has second derivative in absolute value at most $(57/125+(4/25)(4+24/5))/3<1$. The same bound applies to its first derivative with respect to any cosine regarded as a variable in $[-1,1]$.
* For the corner integrand take the product of the other two nonnegative factors. Differentiating the remaining factor twice has absolute value at most one.

Adding the quadratic and taking a maximum preserves convexity. Integrating the chord of the added quadratic bounds the true average by the trapezoid average plus $B(\pi/n)^2/12$. When replacing the three averages one at a time, the mean of $B$ is one under any combination of exact or trapezoid averages in the other variables. Hence the total allowance is $\pi^2/(4n^2)$.

The [calculation](verify.py) uses the alternating series in Machin's formula for $\pi$, a rational angle approximation with error below $10^{-15}$, and the degree-26 cosine Taylor polynomial with error at most $(22/7)^{27}/27!$. It rounds cosines upward to multiples of $10^{-10}$, clipped above at one. Symmetry of opposite nodes gives lower bounds by negation and verifies that every bracket has width at most $2\cdot10^{-10}$. The corner integrand is nondecreasing in each cosine. For the face integrand add $6\cdot10^{-10}$ for node uncertainty by the derivative bound. Exact integer summation with endpoint weights, symmetry of the final two variables and the stated allowances gives upper bounds $0.112755453$ and $0.619500581$ respectively. These estimates need no floating-point assumptions.

## Scope and related work

[Chao et al.](https://arxiv.org/abs/2109.05667) motivate extending electromagnetic limits beyond driven linear response. [Mohajan et al.](https://arxiv.org/abs/2307.06414) and [Chao, Hammond and Johnson](https://arxiv.org/abs/2502.09821) study related nonlinear bounds for second-harmonic generation and Raman scattering. [Li and Schotland](https://arxiv.org/abs/1506.09009) discuss the nonlinear optical theorem. Here the Kerr inequality uses a two-solution difference constraint in addition to power balance. It can be conservative for high contrast or large diameter.

[Rechtsman and Torquato](https://doi.org/10.1103/PhysRevB.80.155126) give related low-contrast bandgap results. [Itin](https://arxiv.org/abs/2611.32789) reports low-index-contrast gaps at higher band numbers. The exclusion here is specific to bands two and three in the stated cell. It makes no exclusion for arbitrary band numbers or Bravais lattices. Contrast here means a ratio of **permittivities**, the square of the index ratio for nonmagnetic dielectrics.
