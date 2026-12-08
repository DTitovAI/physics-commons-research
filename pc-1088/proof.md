# A sharp broadband limit for nearly filled high-index films

## 1. Claim and scope

Use units in which vacuum speed and wave impedance are one. The lateral cell is any fixed two-dimensional torus, with integration over it normalized by its area. The slab is $0<z<d$, where $d>0$ is fixed. There is vacuum at $z<0$ and a perfect electric conductor (PEC) at $z=d$. All materials are local, scalar, reciprocal and nonmagnetic. Write $p$ for the Laplace variable, so physical positive frequencies are approached at $p=0^+-i\omega$.

Fix $\Omega>0$ and a closed band $I=[a,b]\subset(0,\Omega)$ of positive length. In instance $M\to\infty$ the absorber has permittivity

$$
\epsilon_M(p)=1+\frac{\Omega^2 M^2}{p^2+\gamma_M p+\Omega^2},
\qquad \gamma_M=\Omega M^{-4/3}.
$$

The amount of absorber per projected area is prescribed as $d-\delta_M$, with $0\le\delta_M<d$ and $\delta_M=o(M^{-3})$. The remaining material may be vacuum. One may also allow any fixed finite list of lossless-on-band dielectrics. They obey the reality symmetry, are analytic with $\operatorname{Re}[p(\epsilon(p)-1)]\ge0$ in the right half-plane and are finite on its positive real axis. The absorber obeys the same passivity inequality since its $p(\epsilon-1)$ is a positive multiple of $1/(p+\gamma_M+\Omega^2/p)$. Design variables are the material regions, fixed across frequency. There is no minimum feature size. The field and flux statements apply to periodic dielectric partitions with the usual passive scattering solution, including piecewise Lipschitz patterns. Scattering uses the causal limiting-absorption convention at real frequencies. Only almost-everywhere spectral values enter.

For a fixed incidence direction let $s$ be the horizontal slowness vector, $q=\sqrt{1-|s|^2}=\cos\theta\ge q_*>0$. Use TE or TM, with vacuum tangential admittance $Y=q$ or $1/q$ respectively. The angular distribution may have atoms, and the two polarizations may have different weights. Write $d\lambda$ for a finite measure on directions and these polarization labels. Let $w(\omega,s,\mathrm{pol})$ be nonnegative continuous on the band and the compact angular parameter space, with integral one against $d\omega\,d\lambda$. Sharp band edges are allowed. Define $\bar A$ by this weighted mean of the power fraction dissipated in the absorber.

**Theorem.** For each $M$ optimize over *all* such patterns with these data, including those that couple polarizations and diffraction orders. Then

$$
\lim_{M\to\infty} M\sup_{\rm patterns} \bar A
=4\int\!\int_I w(\omega,s,\mathrm{pol})\,Y\sqrt{1-(\omega/\Omega)^2}\,d\omega\,d\lambda.
\tag{1}
$$

The planar absorber against the conductor with the missing volume left as a vacuum cap attains this coefficient. Section 4 gives a finite-instance bound. The theorem compares a sequence of fixed-data optimization problems. The material may not be varied during the optimization in any one of them. The condition on the missing volume is restrictive. No conclusion about a fixed positive void fraction follows.

## 2. The specular port at complex frequency

Use tangential electric polarization vectors along the vacuum eigenaxes. Let $Y_0$ denote the matrix with eigenvalues $q,1/q$ on TE and TM. At normal incidence use any orthonormal axes. Take the incident tangential electric vector $u$ real with $u^T Y_0u=1$ along the selected axis. Let $v$ denote the reflected specular tangential electric vector at $z=0$, and $r=u^T Y_0 v$.

Factor out $\exp(-p s\cdot x_\parallel)$ in the fields. The remaining fields are periodic and satisfy

$$
C_s E=-pH,\quad C_s H=p\epsilon E,\qquad
C_s=\nabla\times-p\,s\times .
$$

Here $s$ is extended by zero in the normal direction. The fundamental exterior waves have exponents $\mp pqz$. Inward normal flux for that harmonic at the surface is $1-v^*Y_0v$ in the convention $\operatorname{Re}(E\times\bar H)$, since cross terms have zero real part. In the periodic variables the negative real flux divergence is

$$
(\operatorname{Re}p)\big(|E|^2+|H|^2-2s\cdot\operatorname{Re}(E\times\bar H)\big)
+\operatorname{Re}[p(\epsilon-1)]|E|^2.
\tag{2}
$$

This follows directly by the curl equations. The bracket equals $|H-s\times E|^2+|E|^2-|s\times E|^2$ and dominates $q^2|E|^2$. It also dominates $(1-|s|)(|E|^2+|H|^2)$. Every nonzero exterior Fourier harmonic is outgoing and decays at negative infinity for $\operatorname{Re}p>0$. Integrating (2) in the exterior for that harmonic gives nonpositive flux into the slab. The harmonics are orthogonal in the period average. Integration in the slab, where the bottom flux vanishes, thus gives

$$
(\operatorname{Re}p) q^2\|E\|_{L^2(\mathrm{slab})}^2
\le 1-v^*Y_0v \le 1-|r|^2 \le 2\operatorname{Re}(1+r).
\tag{3}
$$

For clarity, analyticity here uses fixed *direction*, not fixed lateral wavenumber. A realization on the periodic half-cylinder $z<d$ uses the operator
$(p\epsilon E-C_s H,pH+C_s E)$ on square-integrable fields. Its derivative part $(-\nabla\times H,\nabla\times E)$ is skew-adjoint with the PEC tangential condition on $E$ and maximal curl domain for $H$ (the minimal and maximal curls are adjoint by integration by parts). The remaining bounded multiplication part has Hermitian part bounded below by $(1-|s|)\operatorname{Re}p$ by (2). The closed operator and its adjoint are bounded below by this positive constant. Closed range and zero adjoint kernel give an inverse. Local bounded analytic perturbation gives analytic dependence. To insert the incoming wave, multiply it by a smooth cutoff equal to one far in the vacuum and zero near the slab. Its equation error has compact support. Solve for the square-integrable correction with the opposite error. The correction selects decaying outgoing modes at negative infinity. The specular coefficient can be extracted by averaging in a finite vacuum strip and using the two fundamental exponentials, or by the tangential electric and magnetic port projections. This proves that $r$ is analytic and contractive. Real coefficients give $r(\bar p)=\overline{r(p)}$.

On the physical axis write $r_\omega=r(0^+-i\omega)$. The usual power balance gives

$$
0\le A(\omega)\le 1-|r_\omega|^2
=2\operatorname{Re}(1+r_\omega)-|1+r_\omega|^2 .
\tag{4}
$$

Dropping all outgoing power except the co-polar specular part is the only channel relaxation. At a regular frequency (4) follows by integrating the real Poynting identity. Equivalently the interior dissipation for the limiting field is bounded by the lower limit of the nonnegative dissipation integrals in (2), while the specular Schur function has boundary values almost everywhere. Isolated thresholds or singular frequencies need no assigned weight.

## 3. A volume estimate by comparison to a filled slab

Fix $p>0$ real. Put $T=1+r(p)\ge0$, and let $r_f,T_f$ refer to the homogeneous fully filled slab. Take its reference field $(E_f,H_f)$ at the opposite horizontal slowness $-s$ with the same incident tangential vector $u$. By symmetry the reference reflection is $r_f$. For $k=\sqrt{\epsilon_M(p)-|s|^2}$ the internal tangential admittance $Y_i$ is $k$ for TE and $\epsilon_M/k$ for TM. The PEC input admittance is $Y_i\coth(pkd)$. Thus

$$
T_f=\frac{2Y}{Y+Y_i\coth(pkd)},\qquad
\|E_f\|_\infty\le B_f=
\frac{T_f}{\sqrt Y}\left(1+\frac{|s|}{k}\coth(pkd)\right).
\tag{5}
$$

Indeed, the tangential field is $T_f u\sinh(pk(d-z))/\sinh(pkd)$. The normal TM component has the corresponding cosh profile with the extra factor $|s|/k$ by transversality. The displayed bound also works for TE.

The two horizontal Bloch factors cancel in the unconjugated reciprocity identity. Integrate $\nabla\cdot(E\times H_f-E_f\times H)=p(\epsilon-\epsilon_M)E\cdot E_f$ in the slab, using the full fields in this divergence. Only the specular harmonic pairs with the reference at the top. The upper face with outward normal $-e_z$ gives $2(r_f-r)$, since its two tangential electric traces are $u+v$ and $(1+r_f)u$ and the inward magnetic port data are $Y_0(u-v)$ and $(1-r_f)Y_0u$. Periodic side fluxes cancel and the PEC term vanishes. Consequently with $D=\max_j|\epsilon_j(p)-\epsilon_M(p)|$ over the available other materials,

$$
|T-T_f|\le \frac{pD B_f}{2}\sqrt{\delta_M}\,\|E\|_2
\le K\sqrt T,\qquad
K= D B_f\sqrt{\frac{p\delta_M}{2q^2}}.
\tag{6}
$$

This estimate only uses the volume of the other materials. In particular it allows field concentration in small gaps. At each fixed $p>0$, uniformly over the cone, $k/M\to \Omega/\sqrt{p^2+\Omega^2}$, $D=O(M^2)$, $B_f=O(1/M)$ and $K=o(M^{-1/2})$. Since $\sqrt T\le\sqrt{T_f}+K$, (6) implies

$$
M T(p)\longrightarrow 2Y\sqrt{1+(p/\Omega)^2}.
\tag{7}
$$

This holds along every sequence of allowed patterns. Only the value of $Y$ varies if directions vary, in which case take a convergent subsequence.

## 4. A finite bound and a sharp band limit

For real $p>0$ use the Poisson formula for the bounded harmonic function $\operatorname{Re}(1+r)$ and combine positive and negative frequencies by reality. This gives

$$
T(p)=\int_0^\infty P_p(\omega)\operatorname{Re}(1+r_\omega)\,d\omega,
\qquad P_p(\omega)=\frac{2p}{\pi(p^2+\omega^2)} .
$$

For a given angle and polarization any $p>0$ gives the finite bound

$$
\int_I w A\,d\omega\le
\min\left\{\int_I w\,d\omega,\
2\sup_I(w/P_p)\left(\frac{K+\sqrt{K^2+4T_f}}{2}\right)^2\right\}.
\tag{8}
$$

This follows from (4), positivity and the positive root of the quadratic in $\sqrt T$ in (6). Formula (8) applies to other scalar absorbers satisfying the stated passivity conditions as well, with their values in (5) and (6). For a sharper asymptotic it is important to use *all* the positive real $p$ data.

Define finite positive measures on the compact interval $[0,\infty]$ by
$d\nu_M=M P_1(\omega)\operatorname{Re}(1+r_\omega)\,d\omega$. Their masses are $MT(1)$ and are bounded. For the continuous functions $h_p=P_p/P_1=p(1+\omega^2)/(p^2+\omega^2)$ with $h_p(\infty)=p$, (7) specifies the limiting integrals. These determine a unique measure. Indeed the closed linear span contains $1=h_1$ and $(p^2+\omega^2)^{-1}$ for $p\ne1$ and then for $p=1$ by continuity. It is an algebra by partial fractions and uniform limits for repeated poles. It separates points including infinity. Apply Stone–Weierstrass.

The limit is

$$
d\nu=2Y P_1(\omega)\sqrt{(1-(\omega/\Omega)^2)_+}\,d\omega
+\frac{2Y}{\Omega}\,d\delta_\infty.
\tag{9}
$$

To check this, substitute $\omega=\Omega\sin t$ and then $x=\tan t$ to get

$$
\int_0^\Omega P_p(\omega)\sqrt{1-(\omega/\Omega)^2}\,d\omega
=\frac{\sqrt{p^2+\Omega^2}-p}{\Omega}.
$$

For example the transformed integral is $(2p\Omega/\pi)\int_0^\infty [(1+x^2)(p^2+(p^2+\Omega^2)x^2)]^{-1}dx$. The atom in (9) supplies the missing $p/\Omega$ term after factoring out $2Y$. In particular mass that escapes to high frequencies must be retained in the transform argument.

Testing this weak convergence against $w\,\mathbf 1_I/P_1$ is valid since the endpoints have zero limiting mass. Thus

$$
M\int_I 2w\operatorname{Re}(1+r_\omega)\,d\omega
\ \longrightarrow\ 4Y\int_I w\sqrt{1-(\omega/\Omega)^2}\,d\omega.
\tag{10}
$$

The convergence is uniform over designs and the cone. A contrary sequence has a subsequence with convergent direction and constant polarization label. Equations (5)–(7) give that subsequence the stated transform limit with the limiting admittance, and the weights on the band converge uniformly. The masses are uniformly bounded. This contradicts any fixed discrepancy. Integration in angle and (4) give the upper half of (1) even for a sequence of near optimizers.

## 5. Attainment without a pattern

Take the absorber in $\delta_M<z<d$ and vacuum elsewhere above the PEC. There is neither polarization conversion nor diffraction, and (4) is an equality in its first power bound $A=1-|r_\omega|^2$. On $I$ write $D_\omega=\Omega^2-\omega^2$ and $k_\omega=\sqrt{\epsilon_M(0^+-i\omega)-|s|^2}$ with positive imaginary part. Uniformly,

$$
\operatorname{Re} k_\omega\sim \frac{M\Omega}{\sqrt{D_\omega}},\qquad
\operatorname{Im} k_\omega\sim
\frac{\Omega^2\omega}{2D_\omega^{3/2}}M^{-1/3}.
$$

For the imaginary part use $2\operatorname{Re} k_\omega\operatorname{Im} k_\omega=\operatorname{Im}\epsilon_M$. The band stays away from zero and the material resonance. Define $Y_i$ as in (5) with $k_\omega$, $\rho=(Y-Y_i)/(Y+Y_i)$ and $h=\exp(2i\omega k_\omega(d-\delta_M))$. The slab reflection at the material face is

$$
r_s=\frac{\rho-h}{1-\rho h},\qquad
1+r_s=\frac{(1+\rho)(1-h)}{1-\rho h}.
$$

This follows by imposing zero tangential electric field at the conductor and matching the tangential fields at the top. Both admittances have positive real part (for TM use $Y_i=k_\omega+|s|^2/k_\omega$). Hence $|\rho|\le1$, $|1+\rho|=O(M^{-1})$ and $1-|h|\ge c M^{-1/3}$ for large $M$, with $c>0$ independent of the angle. Multiplication by the cap factor $\exp(2i\omega q\delta_M)$ gives $|1+r_\omega|=O(M^{-2/3})$. Thus $M|1+r_\omega|^2=O(M^{-1/3})\to0$ uniformly, including at cavity resonances. Now (10) and the exact identity in (4) give the lower half of (1).

## 6. Comparison and finite example

Use the exponential estimate of Collin and Giteau as a comparator with the isotropic factor $F=4n^2$. Write $n=\operatorname{Re}\sqrt{\epsilon_M}$ and $\alpha=2\omega\operatorname{Im}\sqrt{\epsilon_M}$ for intensity attenuation. Here $n=\Theta(M)$ and $\alpha=\Theta(M^{-1/3})$ uniformly on $I$. Thus the weighted proxy $\langle1-\exp[-4n^2\alpha(d-\delta_M)]\rangle$ tends to one with exponentially small error in $M^{5/3}$. The same limiting comparison holds with $d$ or the larger angle-restricted factor. By (1) the difference between the proxy and the attainable supremum equals $1-C/M+o(1/M)$, where $C$ is the right-hand side of (1). This describes a loss of attainability when very little pattern volume is available. The proxy is a reference value. Its mode density and coupling assumptions are not imposed on the optimized patterns. There is no contradiction with an upper estimate.

For $d=1$, $\Omega=3$, $I=[1,2]$, $\delta_M=M^{-4}$, only vacuum as filler, equal polarization weights, frequency uniform on the band and $q$ uniform on $[1/2,1]$, the coefficient is

$$
C=2(3/4+2\log 2)\int_1^2\sqrt{1-\omega^2/9}\,d\omega
=3.6692461798\ldots .
$$

There is a non-asymptotic separation too. At $M=1000$ and $p=1$ we have $k\ge0.9M$, $D\le M^2$, $\coth(k)<2$, $Y_i\ge k$ and $Y\le2$. Then $T_f\le4.5/M$, $B_f\le4/M$ by (5) with $T_f/\sqrt{Y}\le 2\sqrt 2/k$, and $K\le6/M$. Hence $T\le(\sqrt{4.5/M}+6/M)^2<0.0055$. On the band $P_1\ge 2/(5\pi)>7/55$, so (8) for the unit spectral weight gives **mean absorption below 0.087** for every pattern. In contrast $\operatorname{Re}\epsilon_M\ge 0.81 M^2$, $|\epsilon_M|\le4M^2$ and $\operatorname{Im}\epsilon_M>40$ throughout the band (use $5\le D_\omega\le8$ and $\gamma_M=0.0003$). These imply $0.9M\le n\le2M$ and $\operatorname{Im}\sqrt{\epsilon_M}>0.01$. The exponential comparator exceeds 0.999. This is a deliberately high-contrast mathematical instance, with a void fraction of $10^{-12}$, not an estimate for an ordinary solar cell.

The references and reproduction instructions are in [README.md](README.md). The numerical examples are independent checks of the formulas. The proof of the bound over all patterns is analytical.
