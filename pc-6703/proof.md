# An exact observer-frame occupation test and a common angular closure

Denis Titov (Independent researcher) · Physics Commons PC-6703

## Frame and moment conventions

At one event, fix a positive comoving energy \(\varepsilon\), a fluid orthonormal tetrad with time vector \(u\), and a future unit observer \(n\). Use signature \((-+++)\). A massless particle has \(p^{\hat\mu}/\varepsilon=l^{\hat\mu}=(1,\ell)\), \(\ell\in S^2\). Define the sign of \(v\) by \(-n_{\hat\mu}l^{\hat\mu}=W(1+v\cdot\ell)\), where \(W=-n\cdot u\) and \(|v|<1\). Write \(\langle\cdot\rangle\) for the uniform angular average.

In these units the stress at this energy is proportional to \(T^{\hat\mu\hat\nu}=\langle f l^{\hat\mu}l^{\hat\nu}\rangle\). Divide out the same known positive spectral factor from the evolved moments. The observer energy and spatial flux specify the single four-vector \(U^\mu=-T^{\mu\nu}n_\nu=E n^\mu+F^\mu\), \(F\cdot n=0\). Transform this **vector** into the fluid tetrad and divide by \(W\). Its components are
\[
 (m,j)=\langle w(1,\ell)f\rangle,\qquad w=1+v\cdot\ell .
\]
The energy coordinate throughout is comoving. For a distribution measured at fixed observer energy, a direction-dependent change of energy bins would be needed first. Metric, densitization and unit factors must be undone consistently before using the formulas. Everything in this section applies in a curved spacetime, pointwise in an orthonormal frame.

## Sharp criterion

For \(0\le h\le1\), set
\[
 B(h)=h^2-\tfrac23h^3,\qquad
 C_m(h)=h^2+m(1-2h)=(h-m)^2+m(1-m).
\]
**Theorem.** An angular occupation \(0\le f\le1\) yields the given \(m,j\) if and only if
\[
 0\le m\le1,\qquad |j-B(h)v|\le C_m(h)\quad\hbox{for every }h\in[0,1].
 \tag{1}
\]
The endpoints \(m=0,1\) have respectively \(j=0,v/3\) and \(f=0,1\) almost everywhere. For rational input (1) is decidable by univariate polynomial sign tests in degree at most six, including equality. For \(v=0\) it gives the usual fermionic bound \(|j|\le m(1-m)\).

**Proof.** The set of moments is a compact convex subset of \(\mathbb R^4\): take the continuous image in the weak-star topology of the weak-star closed interval \(0\le f\le1\) in \(L^\infty\). The support in direction \((-t,e)\), \(|e|=1\), is \(\langle w(e\cdot\ell-t)_+\rangle\), by choosing a filled spherical cap. With \(x=e\cdot\ell\), the normalized marginal is \(dx/2\) on \([-1,1]\); the azimuthal mean of \(v\cdot\ell\) is \(x(v\cdot e)\). For \(t=1-2h\) this gives
\[
\tfrac12\int_t^1(x-t)\,[1+(v\cdot e)x]\,dx=h^2+B(h)(v\cdot e).
\]
Rearrange \(e\cdot j-tm\le h^2+B(h)v\cdot e\) and maximize over \(e\) to obtain (1). For \(t>1\) the support is zero, and the \(t=1\) inequality and \(m\ge0\) imply the requisite bound. For \(t<-1\) the support is \(e\cdot v/3-t\), covered by \(t=-1\) and \(m\le1\). Directions with zero spatial coefficient require only \(0\le m\le1\). These exhaust the separating hyperplanes, proving sufficiency. Strict positivity of \(w\) gives the unique endpoint occupations. Squaring (1) introduces no extraneous points since \(C_m\ge0\). This is an explicit evaluation of the support-function principle for a [lift zonoid](https://doi.org/10.1214/aos/1069362382) with tilted spherical density \(w\).

In particular the two endpoint, or particle/hole cone, tests alone can accept impossible data. Let \(v=(3/5,0,0),m=1/2,j=(1/10,0,3/10)\). The two endpoint norms are each \(\sqrt{1/10}<1/2\). At \(h=1/2\), however, the distance is \(3/10\) and the allowed radius is \(1/4\). Conversely the physically filled hemisphere \(\ell_z\ge0\) at this boost gives \(j=(1/10,0,1/4)\), whose length exceeds \(m(1-m)\). Applying the zero-boost ball directly to the transformed vector would reject it.

## One occupation for the second and third moments

Take \(0<m<1\). The constant occupation \(f=m\) provides a center \(j_0=mv/3\). This point is strictly inside the slice: at every \(h,e\), comparison with the maximizing cap gives a strictly positive support gap since \(0<m<1\) and \(w>0\). This also holds at \(t=\pm1\), and compactness makes the minimum strictly positive.

For \(j\ne j_0\) let \(u_j=(j-j_0)/|j-j_0|\). Along this ray the boundary is \(j_b=j_0+r_*u_j\), where, with \(a_h=j_0-B(h)v\),
\[
 r_*=\min_{0\le h\le1}
 \left[-u_j\cdot a_h+
 \sqrt{(u_j\cdot a_h)^2+C_m(h)^2-|a_h|^2}\right].
\]
This follows by intersecting each ball in (1) with the ray. At any minimizing \(h_*\) define \(e=(j_b-B(h_*)v)/C_m(h_*)\) and \(t_*=1-2h_*\). The unit vector \(e\) exposes \(j_b\). Equality in the support integral forces the realizing occupation to equal \(\mathbf1_{e\cdot\ell\ge t_*}\) almost everywhere. Existence of a realizing occupation follows from the criterion. A zero-area or full-area cap cannot give an interior mass, so \(0<h_*<1\). An interior point on the ray is realized by
\[
 f_{\rm cl}=(1-\lambda)m+\lambda\,\mathbf1_{e\cdot\ell\ge t_*},
 \qquad \lambda=|j-j_0|/r_* .
\]
Use \(f=m\) at the center. Boundary states have \(\lambda=1\). This recovers pressure and third moment from a single Pauli-admissible occupancy at every realizable input. The angle integrals are algebraic in the recovered cap parameters. For unweighted comoving tensors of rank \(0,1,2,3\) define \(A_k=(1-t_*^{k+1})/[2(k+1)]\) and \(P=I-ee^\mathsf T\). The cap tensors are respectively
\[
 A_0,\quad A_1e_i,\quad A_2e_ie_j+\tfrac12(A_0-A_2)P_{ij},\quad
 A_3e_ie_je_k+\tfrac12(A_1-A_3)(e_iP_{jk}+e_jP_{ik}+e_kP_{ij}).
\]
For the isotropic unit occupancy these tensors are \(1,0,I/3,0\). Combine the two sets using the coefficients in \(f_{\rm cl}\). The resulting comoving moments transform as tensors. In particular \(m=J+v\cdot H,\ j=H+Kv\) in the normalized variables. The error of recovering an unspecified distribution's higher moments need not vanish.

## Sharp limits on what the input can predict

Align \(z\) with the boost (or select any axis if \(v=0\)). At the data \(m=1/2,\ j=v/6\), the minimax absolute error in predicting the comoving transverse shear \(K_{xx}-K_{yy}\) from these data is **\(2/(3\pi)\)**. The minimax error for the transverse third harmonic \(Q_{xxx}-3Q_{xyy}\) is **\(3/16\)** even if one additionally supplies the full pressure \(K=I/6\). These are errors for the specified, unnormalized tensor-component combinations, in the angular-average convention above.

Write \(\mu=\ell_z\), with azimuth \(\phi\). For harmonic \(k=2\) or 3, take the two complementary occupations \(\mathbf1_{\{\pm\cos(k\phi)>0\}}\). At each \(\mu\) these fill half of the azimuth. Their azimuthal first harmonics vanish by rotation through \(2\pi/k\). Hence the mass and boosted flux are precisely the indicated \(m,j\), for every \(|v|<1\). When \(k=3\) the second azimuthal harmonics vanish as well, giving the identical full comoving pressure \(I/6\).

The shear kernel is \((1-\mu^2)\cos(2\phi)\), and the third-harmonic kernel is \((1-\mu^2)^{3/2}\cos(3\phi)\). Each target is maximized over all \(0\le f\le1\) by filling the positive kernel and minimized by its complement. The azimuthal average of the positive part of either cosine is \(1/\pi\); the polar averages are \(2/3\) and \(3\pi/16\), respectively. Thus the extreme values are the claimed opposite endpoints. Convex mixtures fill each interval. Any prediction at the shared input incurs at least its half-width on one of the two endpoints, and predicting zero attains that worst-case bound. These are two separate scalar minimax statements, not a joint optimality assertion for the full tensors. The isotropic output of the radial closure at this input attains both scalar guarantees.

## A positive remap and exact benchmark errors

One use is a first-order positive remap on cells with a local frame and comoving energy grid. Trace sample directions at the destination to their geodesic footpoints, use their source frames, energies and directions, and evaluate the stored reconstructed occupations there. Interpolate the resulting *occupations* with nonnegative coefficients of sum one (including prescribed boundary data when needed). On a destination angular patch assign a constant equal to a convex average of these values. Integrate that patch's constant against its exact angular moments in the destination frame. The explicit piecewise-constant occupation proves joint continuum realizability of this update even when footpoints lie in different energy bins. Replacing a patch by a point mass need not give this property. For fixed nonnegative emission and absorption rates, the exact local update is a convex combination of the incoming value and \(\eta/(\eta+\kappa)\), with incoming weight \(\exp[-(\eta+\kappa)\Delta]\). At zero total rate use the identity. Thus positivity is independent of step size for this collision substep. Application to a general conservative moment solver would additionally require consistent phase-space fluxes, including the energy flux.

The following tests use dimensionless moments:

* Isotropy and a saturated beam with a sharp angular edge are exact for every boost. A non-axial example in the verification uses \(v=(3/5,0,0)\), a cap normal \((3/5,4/5,0)\) and \(h=1/3\). The certificate tests the cap point, a point on the interior radial segment, and exterior perturbations directly in rational arithmetic.
* With \(v=(3/5,0,0)\), a smooth dipole \(f=1/2+3\ell_z/8\) has \(m=1/2\) and \(j=(1/10,0,1/8)\). The radial closure is \(1/4+\tfrac12\mathbf1_{\ell_z\ge0}\). Both give \(K=I/6\). The exact \(zzz\) third moment is \(3/40\); the closure gives \(1/16\), an absolute error of \(1/80\). This example tests a boost transverse to the anisotropy.
* In a spatially flat expanding FLRW spacetime, homogeneous collisionless massless particles keep \(a\varepsilon\) constant for comoving fluid, where \(a\) is the scale factor. An expansion ratio \(3/2\) sends the footpoints of destination energies \([1,2]\) into \([3/2,3]\). Take unit occupation for source energies below 2 and zero above. With destination bin average weighted by \(\varepsilon^2d\varepsilon\), the exact occupation after this step is \((2^3-(3/2)^3)/(3^3-(3/2)^3)=37/189\). A remap using the integrated overlap of the two energy intervals reproduces this value.

## Scope and prior work

[Chu et al.](https://arxiv.org/abs/1809.06949) developed realizability-preserving fermion transport in the static-background setting. [Laiu et al.](https://arxiv.org/abs/2309.04429) studied a first-order velocity approximation. [Hunter et al.](https://arxiv.org/abs/2501.06388) studied special-relativistic transport at all fluid speeds with a Maxwell–Boltzmann closure. [Richers](https://arxiv.org/abs/2009.09046) compares third-order closures against transport data. The support calculation above supplies a closure-independent **full boosted fermion** membership criterion, a cap reconstruction and an explicit error test for a smooth angular distribution. The local theorem covers arbitrary subluminal boosts. It does not establish the full catalogue goal of a conservative, validated general-relativistic time and phase-space solver, or an error estimate in core-collapse simulations.
