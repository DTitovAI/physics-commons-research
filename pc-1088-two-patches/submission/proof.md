# Absorption with a fixed fill fraction: a two-patch optimum and finite-band bounds

Denis Titov · Independent researcher · [PC-1088](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1088)

## 1. The thin-layer result

Use $e^{-ikt}$ and unit vacuum speed and impedance. The perfectly conducting mirror is at $z=0$. The layer $0<z<d$ is periodic in the plane on a fixed arbitrary lattice and vacuum lies above. At each thickness prescribe absorber fraction $0<f<1$ (amount $fd$ per area) and optimize over all measurable patterns of that exact volume. A layout cannot depend on frequency, incident direction or polarization. There is no minimum feature size. Phases are local scalar passive nonmagnetic dielectrics.

On a compact band $0<k_0\le k\le k_1$ let the absorber have bounded continuous permittivity $a(k)$, $\beta(k)=\Im a(k)$ bounded away from zero. The other material for §§1–4 is one constant real dielectric $c>0$, including vacuum. The sharp limit below only needs these band data. Section 6 treats a wider choice of fillers at finite thickness.

Write $s$ for the in-plane direction and $q=\sqrt{1-|s|^2}\ge q_0>0$. Normalize the incident normal power to one with common factor $1/2$ suppressed. Write $p_{\rm TM}$ for the incident TM power fraction. Take any normalized illumination law $W$ with a uniformly bounded conditional density in frequency given direction and polarization. It may have atoms in angle. Let $\overline A$ denote the average power fraction dissipated in the absorber. Define a function on $0\le t\le1$,
$$
 g(t)=\int \frac{4|s|^2 p_{\rm TM}}{q}
 \frac{k\beta(k)\,t}{|c+(a(k)-c)t|^2}\,dW .
$$
The upper concave envelope $g^\cap(f)$ is the largest interpolation at $f$ between two graph points bracketing $f$, including the single point $f$.

**Theorem.**
$$
 \sup_{\rm patterns}\overline A = d\,g^\cap(f)+O(d^2(1+|\log(d/\ell)|)),\qquad d\downarrow0. \tag{1}
$$
Here $\ell$ is a fixed cell length. The uniform upper error is $O(d^2)$. Two patches incur the extra edge estimate proved below. For a single optimal filling fraction both errors are $O(d^2)$. All outgoing orders are allowed. A single pair of local filling fractions, chosen **after** averaging the graph over the band and cone, attains the leading supremum. The TE-only case has a different nonzero scale in §5. This changes the regime of [#363](https://github.com/OpenRSI-Foundation/physics-commons/issues/363), which required a high-index limit and vanishing missing volume.

## 2. Uniform reduction from Maxwell theory

Here and below propagation at Rayleigh thresholds themselves may be omitted as a null set. We use the outgoing scattering solution at regular frequencies, or a passive limiting value where the problem is defined. The thin theorem applies to patterns with defined absorptance almost everywhere. Its attaining sequences can use simple dielectric columns.

Reflect across the conductor, extending the permittivity evenly and electric fields odd tangentially and even normally. Remove the incident phase $e^{ik s\cdot x_\parallel}$. Use $L^2$ with cell average and vertical average on $(-d,d)$, so both the mirror extension and restriction preserve the normalized norm. Let $F$ be the incident wave plus its bare-mirror reflection. For a unit-power tangential incident vector $u_t$ (TE magnitude $1/\sqrt q$, TM magnitude $\sqrt q$ in pure states),
$$
 F_t=-2i u_t\sin(kqz),\quad F_z=2(s\cdot u_t)\cos(kqz)/q,\quad
 F_0=C e_z,\quad |C|^2=4 |s|^2 p_{\rm TM}/q.
$$
In particular $\|F_0\|\le 2/\sqrt q$ and $\|F-F_0\|\le 2kd/\sqrt q$, by comparing each traveling wave to its value at zero. For the absorber indicator $m$,
$$
 A=k\beta d\,\|mE\|^2.
$$
Let $S$ compress the longitudinal Fourier projection in the full periodic cylinder to the doubled layer. Use lateral vectors $G$ of the **unshifted** reciprocal lattice and continuous vertical Fourier variable. The symbol at $(G,\zeta)$ is the projection onto that vector. Thus $0\le S\le I$ and $Se_z=e_z$ in the layer. Put $X=\epsilon-1$. The field equation is
$$
 E=F+(-S+H)XE,\qquad \|H\|\le 2d\,B(k,s). \tag{2}
$$
One explicit $B$ is the maximum of $32k$ and the numbers
$$
4(k^2+|b|^2)/|w|+2|G|,\qquad
 b=G+ks,\quad w=\sqrt{k^2-|b|^2},\quad |G|<4k
$$
with outgoing square root.

To verify (2), apply the outgoing dyadic $(k^2 I+\nabla\nabla^T)$ to the scalar Green function. For a lateral vector $b$ the scalar kernel is $i e^{iw|r|}/(2w)$ with $r=z-z'$, as follows from its derivative jump. Away from zero multiply it by
$$
\begin{pmatrix}
 k^2 I_2-bb^T&-\operatorname{sgn}(r)b w\\
 -\operatorname{sgn}(r)b^T w& |b|^2
\end{pmatrix}.
$$
The normal entry also has a contact term $-\delta_0$. The static negative projection has the same contact term and the remaining kernel given by $k=0$, $b=G$, $w=i|G|$, with zero remainder at $G=0$. Their difference at low indices satisfies the displayed bound by the triangle inequality. For $v=|G|\ge4k$, $\rho=|w|$ lies between $v/2$ and $5v/4$ and $|\rho-v|\le2k$. The matrix numerators differ by at most $7vk$ in norm, by expanding the two products and the mixed term. The static numerator has norm at most $2v^2$. Use $|1/\rho-1/v|\le4k/v^2$ and $|e^{-\rho |r|}-e^{-v|r|}|\le 2k|r|e^{-v|r|/2}\le4k/v$. This gives the claimed $32k$. The interval Schur bound in each block and Parseval prove (2). The reflected volume equation follows by the PEC parity and uniqueness of free outgoing Fourier solutions away from thresholds. In particular no truncation of evanescent or propagating orders occurs.

For completeness, in the two-phase class $H$ is compact at each regular frequency. The large-$v$ estimate above before discarding the exponent is bounded by a constant times $k(1+v|r|)e^{-v|r|/2}$ by the same subtraction. The block norms thus vanish at infinity and each fixed block is compact by its bounded kernel. The static inverse below then makes the equation Fredholm of index zero. For zero incident field, outgoing power and dissipation force $mE=0$ (the nonnegative imaginary quadratic form in §5 gives the same conclusion). Thus $XE=(c-1)E$ everywhere inside the layer. There the ungauged field solves constant-coefficient source-free Maxwell equations and is analytic, since $c>0$ implies zero divergence and hence the scalar Helmholtz equation componentwise. Vanishing on a set of positive measure forces it to vanish identically by real analyticity. This proves uniqueness even when the absorber has no interior. As usual, only frequencies away from the excluded thresholds are involved.

Choose a common rotation $e^{-i\alpha}$ such that the rotated real parts of $1,c,a(k)$ are at least $\delta>0$ throughout the band. This is possible by the assumptions, even if $\Re a$ is negative. Let $M=\sup\|X\|$ and $N=1+M/\delta$. Then $\|(I+SX)^{-1}\|\le N$. Indeed $I+S^{1/2}X S^{1/2}=I-S+S^{1/2}\epsilon S^{1/2}$ has rotated real part at least $\delta I$, and the adjoint has the conjugate estimate. Apply the product inverse formula. Write $U=(I+SX)^{-1}F_0$. For $\eta=2dBMN<1$ a norm series yields
$$
 \|E-U\|\le L=\frac{2N(kd+\eta)}{\sqrt q(1-\eta)},\quad
 |A-k\beta d\|mU\|^2|\le k\beta d L(4N/\sqrt q+L). \tag{3}
$$
Use $1+4k\beta d N^2/q$ instead for $\eta\ge1/2$, by passive power balance. These are finite-thickness absolute errors.

For fixed cone and band there are finitely many candidate anomalies. For $G\ne0$ the quantity $w^2=q^2 k^2-2G\cdot s\,k-|G|^2$ has a simple positive root with derivative there at least $2q_0|G|$. The other root is negative. Hence $B$ has bounded first moment under $W$ and $W(B>y)=O(y^{-2})$ for large $y$, uniformly over angles, by comparing to inverse square-root distance to the finitely many roots. The $G=0$ denominator is $kq$. Integration in (3) therefore gives a uniform $O(d^2)$ error, including windows in which a diffraction order opens.

## 3. One spectral law for all illuminations

Eliminate the uniform host algebraically. With $S_c=c S(I+(c-1)S)^{-1}$, a positive contraction fixing $e_z$, one has on the absorber subspace
$$
 mU=C[cI+(a-c)T]^{-1} m e_z,\qquad T=m S_c m.
$$
This follows by multiplying the static equation by $(I+(c-1)S)^{-1}$ and restricting. The measure $\mu$ of $T$ tested on $m e_z$ has mass $f$. Since $S_c\ge e_z e_z^*$ (the rank-one projection onto the unit constant), $T\ge(m e_z)(m e_z)^*$. Conjugating by $(T+\varepsilon I)^{-1/2}$ and passing to zero gives $\int d\mu(t)/t\le1$. Thus $d\nu=d\mu/t$, completed by any missing probability at zero, has mean $f$. Spectral calculus proves
$$
 \int k\beta\|mU\|^2\,dW=\int g(t)\,d\nu(t)\le g^\cap(f).
$$
In particular the lossless host being independent of frequency makes the **same** spectral law available throughout. The two-point statement follows by taking a supporting line of the upper convex-hull boundary in the plane of $(t,g(t))$. Contact points span the prescribed mean.

## 4. Achievability and the patch edges

Use one lateral periodic coordinate. Divide its period in two intervals of lengths proportional to the maximizing area weights. In patch $j$ use very fine vertical columns of relative width $t_j$ cut periodically along that coordinate, extending through the film. Use an integer number of stripe periods in each patch for exact volume. Let $b$ denote the piecewise-constant filling fraction on the two intervals. A uniform patch is allowed. For any fixed linear combination $\phi$ of the patch indicators,
$$
 \|S(m\phi e_z)-b\phi e_z\|\longrightarrow0 \tag{4}
$$
as the columns are first refined at fixed $d$ and then $d\to0$. In fact for a fixed lateral mode, the vertical Fourier transform of the normalized slab indicator dilates to frequencies of order $1/d$. The projection on a vertical vector thus converges in norm to identity by dominated convergence, first for finitely many modes of $b\phi$ and then by Parseval. The fluctuation $(m-b)\phi$ tends weakly to zero in the plane. At fixed $d$ the norm of the projected normalized vertical profile tends to zero as $|G|\to\infty$, again by dominated convergence of $\zeta^2/(|G|^2+\zeta^2)$. Split off finitely many modes. This proves (4). Since $S_c$ is a continuous function of $S$ fixing zero and one, the same limits follow for $S_c$ (or use its rational formula).

On patch $j$ take the trial field $U_{\rm tr}=C e_z/[c+(a-c)t_j]$. Its residual in $(I+SX)U=F_0$ tends to zero by (4) and the analogous statement for $\phi$ alone. Coefficients are uniformly bounded over the illumination law. The static inverse bound and (3) give attainment to $o(d)$ in the average. A diagonal sequence suffices. If the optimum uses a single fraction throughout, the static residual can be made arbitrarily small at **each fixed thickness** since the mean component is exactly normal constant.

**Edge estimate.** Factor out $C$, using unit vertical forcing in this paragraph. Let $v$ be the trial field for that source, $P=Xv$, and $\bar P$ its lateral coarse value (column average) $(1-1/[c+(a-c)b])e_z$. Write $(\ ,\ )$ for the bilinear integral with no conjugation. The static operator $S$ is real and symmetric. The quadratic expression
$$
 J(v)=2(e_z,Xv)-(v,Xv)-(Xv,SXv)
$$
is stationary at the true static solution $v_*$ and $J(v_*)=(e_z,Xv_*)$. Its imaginary part is exactly $\beta\|mv_*\|^2$, by using $e_z=v_*+SXv_*$ in the Hermitian inner product. The error in $J$ is bounded by $(M+M^2)\|v-v_*\|^2$. As the fine period goes to zero, $S(P-\bar P)$ tends to zero in norm and $P-\bar P$ tends weakly to zero. The residual is $SP-\bar P$ because $v+\bar P=e_z$. Thus its limiting squared norm is at most
$$
 D_d=\langle\bar P,(I-S)\bar P\rangle .
$$
Also $J(v)$ in this limit differs from $(e_z,\bar P)$ by at most $D_d$, by expansion and Cauchy–Schwarz for the positive real operator $I-S$. Hence the error in the static imaginary response is at most $[1+(M+M^2)N^2]D_d$. The imaginary part of the coarse value is the patch average of $\beta b/|c+(a-c)b|^2$.

For a lateral Fourier mode of norm $u>0$, the vertical normalized constant profile has defect $1-(1-e^{-2ud})/(2ud)\le\min(1,ud)$. Integrate the normal kernel $(u/2)e^{-u|z-z'|}$ of $I-S$ to see this. The zero mode has zero defect. The two-interval function has coefficients $O(1/|j|)$ along its reciprocal axis $G_j$, $|G_j|=2\pi |j|/\ell$. Thus $D_d=O((d/\ell)(1+|\log(d/\ell)|))$ by splitting the square sum at $\ell/d$. Constants are uniform on the band. Multiplication by $k|C|^2d$ and (3) prove (1). The construction takes an infimum of the error over actual finite stripe counts, so no homogenized dielectric has to be added to the list of materials.

## 5. Two tests of the optimum

**A two-patch example.** Take vacuum as host, $a=1+4i/k$, $1\le k\le4/3$ with uniform frequency weight, $q=4/5$, pure TM, $f=4/5$. The function $g=7.2h$ with
$$
 h(t)=t\{1-12t[\arctan(1/(3t))-\arctan(1/(4t))]\},\quad h(0)=0
$$
is obtained by averaging $t/(1+(4t/k)^2)$. Its second derivative changes sign once, from minus to plus. For each integrand the sign is that of $y-3$, $y=(4t/k)^2$, for $t>0$. Between the first and last sign changes, $27/16\le y\le16/3$ and the third derivative is positive since $y^2-6y+1<0$. Thus the unique interior root $t_*$ of
$$
 (1-t_*)h'(t_*)=h(1)-h(t_*)
$$
is on the concave piece. Indeed the left minus right starts positive, decreases until the inflection and then increases to zero. The concave envelope follows $h$ to $t_*$ and then the tangent to the endpoint. Numerically $t_*\simeq0.392010$. The optimal coefficient is about $0.710648$ compared with $0.677952$ for a single column filling fraction of $0.8$. This is a relative increase of about $4.82\%$ over that particular design at leading order. It is not a measured efficiency.

**If the normal driving field vanishes.** For TE (including either tangential polarization at normal incidence), vacuum host and $\Re a\ge1$ throughout, one gets instead
$$
 \sup\overline A =
 d^3\frac{1-(1-f)^3}{3}\int 4 q k^3\beta\,dW+o(d^3).
$$
On the absorber use the exact equation with the compressed static comparison for the actual $F$. The static inverse $(I+(a-1)mSm)^{-1}$ on this subspace has norm at most one, so $\|mE\|\le(1+o(1))\|mF\|$ at every nonthreshold illumination uniformly in the shape, by (2). The bare profile has squared magnitude $4\sin^2(kqz)/q$. Its largest leading integral at fixed volume puts the absorber in $(1-f)d<z<d$. This planar arrangement attains the leading estimate since an unshifted laterally constant tangential field is killed by $S$. For domination even near thresholds, the outgoing volume operator has nonnegative imaginary quadratic form. This follows by Fourier transformation in $z$ with a positive infinitesimal in the outgoing denominator $|b|^2+\zeta^2-k^2-i0$; its imaginary part is supported on the propagating sphere where the numerator is positive semidefinite, and the longitudinal part is real. Equivalently integrate the outgoing power of the source. Taking the imaginary part with source $P=(a-1)mE$ gives $\beta\|mE\|^2\le|\langle P,F\rangle|$, hence $\|mE\|\le |a-1|\|mF\|/\beta$. This supplies uniform $O(d^3)$ domination for absorption, completing the argument.

## 6. Bounds at prescribed thickness, including several lossless fillers

Equation (3) already brackets the optimum at a given thickness for the two-phase class: integrate its error for an upper bound added to $d g^\cap(f)$, capped at one. Any specified planar stack gives a lower bound by the two tangential field transfer matrices or direct solution. For example a finite number of layers has a two-component plane-wave state per polarization, propagated in each layer by its two exponentials, with continuity of tangential fields, zero tangential electric field at the mirror and unit incoming power. Use $1-|r|^2$ when the only dissipative phase is the absorber.

Here is a separate upper bound allowing a finite list of dispersive lossless-on-band fillers. Assume scalar causal dielectrics with reality symmetry, $\Re[p(\epsilon(p)-1)]\ge0$ in the right Laplace half-plane and finite values there. Use pure TE or TM (a probabilistic mixture is allowed). For real $p>0$ put $\chi_j=\epsilon_j(p)-1\ge0$. Use the bare mirror field at this Laplace point with tangential and normal components
$$
 F_t=u_t(e^{-pq(d-z)}-e^{-pq(d+z)}),\qquad
 F_n=(s\cdot u_t/q)(e^{-pq(d-z)}+e^{-pq(d+z)}).
$$
Set
$$
 l_j(z)=\frac{q^2\chi_j}{q^2+\chi_j}|F_t|^2-\chi_j|F_n|^2,\qquad
 l_0(z)=\min_{\rm fillers}l_j(z).
$$
Let $L_p$ be $\int_0^d l_0 dz$ plus the integral of the lowest $fd$ length of values of $l_{\rm abs}-l_0$ (increasing rearrangement, splitting ties). Define $R_p=e^{-2pqd}+pL_p/2$. Whenever $R_p>0$, every admissible pattern satisfies
$$
 \int_{k_0}^{k_1}\frac{2p}{\pi(p^2+k^2)}
      [-\log(1-A(k))]\,dk\le -2\log R_p. \tag{5}
$$

**Derivation.** Use the tilted periodic fields of [#363, §2](https://github.com/DTitovAI/physics-commons-research/blob/29f95a57359ae07fcdca6cd6b60908cda869a208/pc-1088/proof.md), reversing the vertical coordinate. For clarity, remove the factor $\exp(-p s\cdot x_\parallel)$ from all fields. With $C_s=\nabla\times-p s\times$ the equations are $C_s E=-pH,\ C_s H=p\epsilon E$. The real part of the vacuum operator on a scattered pair $(U,V)$ controls
$$
 \Re p\int(|V-s\times U|^2+|U|^2-|s\times U|^2)
 \ \ge\ (\Re p)q^2\|U\|^2 .
$$
Indeed the curl block is skew-adjoint with PEC tangential electric trace, and the tilted cross terms give the displayed square. The material term is accretive. On the periodic half-cylinder the same coercivity holds for the adjoint, yielding an analytic inverse by the closed range argument. Cut off the incoming exponential in vacuum and solve for the square-integrable correction. Integrating the flux identity on the slab gives a contractive specular reflection coefficient $r$ in the Laplace half-plane. All outgoing nonzero Fourier orders have nonpositive incoming flux by the same identity integrated in the vacuum exterior. At the physical axis $A\le1-|r|^2$, even with polarization conversion and diffraction.

At real $p$ choose real incident vectors. In this paragraph use physical integrals with lateral average **without** vertical normalization. The vacuum scattered field from source $-p\chi E$ has electric component $E-F$. Applying the preceding vacuum inequality gives
$$
 \int F\cdot\chi E\ge\int \chi |E|^2+q^2|E-F|^2 .
$$
Reciprocity with the vacuum mirror at opposite lateral slowness gives
$$
 -r=e^{-2pqd}+\frac p2\int (F_t,-F_n)\cdot\chi E .
$$
Indeed integrate $\nabla\cdot(E\times H_{\rm ref}-E_{\rm ref}\times H)$, whose value is $p\chi E\cdot E_{\rm ref}$. The lateral phases cancel, the PEC flux vanishes, and the top trace pairs the two specular waves to give $2(r_{\rm ref}-r)$ with $r_{\rm ref}=-e^{-2pqd}$. The reference has the same tangential field and reversed normal component. Subtract $2\int F_n\chi E_n$ from the energy inequality. Minimizing the resulting tangential and normal squares pointwise gives the integrand $l_j$. Rearrangement at fixed fill gives $-r\ge R_p$. Apply the disk mean inequality to $\log|r|$ at $p$, use Fatou on $-\log |r|$, reality symmetry and the power bound to obtain (5).

For a normalized conditional spectral density $w$, write $P_p=2p/[\pi(p^2+k^2)]$. One upper bound on the conditional objective is the average of
$$
 A_{\rm rel}(k)=(1-\lambda P_p(k)/w(k))_+
$$
with $A_{\rm rel}=0$ on the zero-weight set, choosing $\lambda>0$ to use (5) with equality for a positive budget. This follows by maximizing $w A+\lambda P_p\log(1-A)$ pointwise. At budget zero take zero absorption. Average these upper bounds in angle and polarization. Taking several positive multiples of the constraints together is also valid. Subtract this bound from a proposed multiresonant value for a lower bound on its excess over the actual optimum. A negative lower bound alone proves no excess.

**Finite example with a fixed half-filled cell.** Take $a=9+4i/k$, vacuum filler, $k\in[1,2]$ with density $2/k^2$, arbitrary TE directions with $q\in[0.6,1]$, $f=1/2$, $d=1/50$. This causal conduction model has $\epsilon(p)=9+4/p$. From (5), $R_p\ge e^{-2pqd}$ for TE. Dividing by $p$ and sending $p\to0$ yields the log bound $\int [-\log(1-A)]\,dk/k^2\le 2\pi qd$. Jensen gives $\overline A\le1-e^{-4\pi d}<0.223$. In this vacuum case the source estimate of §5 gives the stronger exact finite bound
$$
 A\le 4q k^3\frac{|a-1|^2}{\beta}\,d^3\frac{1-(1-f)^3}{3}
 \le 4\cdot 8\cdot 34\cdot (1/50)^3\frac{7}{24}<0.00254 .
$$
For the isotropic comparator $1-\exp(-4 n^2\alpha f d)$ with $n=\Re\sqrt a$, $\alpha=2k\Im\sqrt a=4/n$ one has $n\ge3$, so its average is at least $1-e^{-0.48}>0.381$. The absolute gap exceeds $0.378$ regardless of the period. This is a comparison of values outside any presumption of bulk mode density. It does not contradict a model within its stipulated regime.

A positive finite-thickness witness in the same example uses a flat absorber in $d/2<z<d$. For TE the scalar vacuum Green kernel on the half-line with the Dirichlet mirror has modulus at most $\min(z,z')$ by the sine solution at the mirror and the outgoing exponential at infinity. The absorber-restricted field equation gives
$\|mE\|\ge \|mF\|/(1+|a-1| k^2 f d^2)$
by the Schur bound. Since $\sin x\ge x(1-x^2/6)$ on this interval, the attained absorption is at least
$$
\frac{(1-0.04^2/6)^2}{(1+\sqrt{80}\cdot4 f d^2)^2}\,
  4 q k^3\beta\, d^3\frac{7}{24}.
$$
The prefactor exceeds $0.985$. This controls one realizable film and does not identify the exact finite-thickness maximizer.

## 7. Boundaries and literature

The sharp asymptotic statement uses a PEC, one absorber and one constant host. Equation (5) is an inequality for broader stacks. The exact supremum for arbitrary thickness, multiple dispersive phases and arbitrary reflectors remains open here. For physical context see [Yu, Raman and Fan](https://arxiv.org/abs/1004.2902), [Collin and Giteau](https://arxiv.org/abs/2407.19559), [material bounds](https://arxiv.org/abs/2109.05667), [Rozanov-type rules](https://arxiv.org/abs/2210.06949) and [two-phase spectral bounds](https://arxiv.org/abs/2006.03830). The response representation and layered-composite idea are classical. The results proposed here concern uniform control of the electromagnetic limit over the design class, its frequency-shared optimum and the fixed-fraction reflection estimate. See [tests](../check.py) and [output](../checks.txt).
