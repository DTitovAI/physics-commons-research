# A closed transport loop and a Sachs-map test for the post-Born CMB phase

Denis Titov · [PC-91740](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91740) · Proposed solution

**Answer.** In the great-circle spin remapping convention, the extra scalar propagation phase is quadratic in first deflections, as in Lewis, Hall and Challinor. There is also a generally much larger lens–lens rotation in a *relative* angle. Inserting that relative rotation as a second spin phase in an already remapped map counts an image rotation twice. The hierarchy refers to angular derivative counting for small-scale structure. A bound $|\beta|\ll|\omega|$ for all lenses would be false.

## 1. Definitions and results

Use an oriented orthonormal screen with $e_1=e_\theta$, $e_2=e_\phi$, $e_1\times e_2=n$ as spatial vectors pointing out from the observer. Write $p\wedge q=p_1q_2-p_2q_1$, $\operatorname{curl}d=\nabla_1d_2-\nabla_2d_1$, $[M]_\times=(M_{21}-M_{12})/2$ for matrices acting on columns. We use the card's explicit $\omega=-\operatorname{curl}d/2$ and $n_s=\exp_n(d)$. Thus the observer-to-source differential has polar angle $-\omega$ and its inverse (the apparent image) has angle $\omega$, to this order. This fixes any index ambiguity in writing a Jacobian. The angle is the polar rotation, with symmetric distortion factored out. A single line of a sheared image can also change direction from shear.

Let $R$ be the source comoving radius, $0<a<b<R$ run from nearer to farther lens, $V_b(n)=2\Psi(\eta_0-b,bn)$, $g_b=\nabla V_b$, $H_b=\nabla\nabla V_b$ with covariant derivatives on the **unit** sky, and $W(a,b)=1/a-1/b$. All double integrals below use $da\,db$ on this triangle. The formulas for the scalar products of two first-order deflections are
$$
 \boxed{\displaystyle
 \beta=\frac12\int_{a<b}\frac{1-(b-a)/R}{ab}\ g_a\wedge g_b,\qquad
 J=\int_{a<b} W(b,R)W(a,b)\,[H_bH_a]_\times .}                       \tag{1}
$$
For the complete geometric map to the fixed sphere, through quadratic order,
$$
 \boxed{\omega=-J-\beta,\qquad-(\beta+\omega)=J.}                     \tag{2}
$$
Here $J$ is the forward polar rotation of the Jacobi map expressed in a **parallel** Sachs frame. The familiar leading transverse-derivative approximation retains only $\omega_{\rm LL}=-J$ in the curl. We give spectra for both definitions. Keeping the small spin phase while using a four-derivative approximation to the image curl does not give an exact identity for their sum at two-derivative accuracy.

As in the standard sky remapping of a primary spin field, identify the radial source screen with the screen of the actual ray by the rotation along the shortest arc between their normals. This is also the orthogonal factor of the projection between those planes. It separates propagation from dependence of the emission tensor on outgoing direction. The latter, perturbations of the visibility function, motion of endpoints, independent vector/tensor modes and intrinsic changes of the source are outside the specified successive scalar deflections. The displayed remapping law would not represent the entire perturbed radiative transfer problem. A freely inserted physical twist in this source identification would change the definition of the source, an important distinction from merely choosing its coordinate basis.

## 2. Exact optical transport and the sign of the phase

For scalar perturbations in longitudinal coordinates divide out the spatial conformal factor, including the scale factor. The optical metric is
$$
 ds^2=-N^2d\eta^2+d{\bf x}^2,\qquad \log N=V+O(\Psi^2).
$$
For potentials in the lapse and spatial factor, the first-order log lapse after this rescaling is their sum. Any quadratic scalar correction to $\log N$ acts linearly at this order and produces no rotation. Conformal rescaling preserves screen angles and null direction transport. Indeed the connection difference on a transverse vector along a null ray is a multiple of that vector plus a multiple of the ray, removed by unit normalization and passage to the screen quotient.

Trace the past ray from the observer using Euclidean arclength $l$ and unit direction $u$. Represent a transported unit screen direction by its purely spatial representative $p\perp u$ modulo the null tangent. Then exactly
$$
 {\bf x}'=u,\quad \eta'=-1/N,\quad
 u'=-(I-uu^t)\nabla_{\bf x}\log N,\quad p'=-u(p\cdot u').           \tag{3}
$$
Indeed the spatial acceleration term is $N\nabla N(\eta')^2$ before projecting away nonaffinity. The spatial connection terms for a purely spatial $p$ vanish since the spatial metric is constant and shift zero. The remaining gauge adjustment is along $u$, fixed by orthogonality. No stationarity is used. Thus $p$ is parallel on the sphere traced by **directions** $u(l)$.

Now go out along that curve from $n$ to $u_s$, take the shortest arc to $n_s$ and return along the reference great circle to $n$. The net angle is the oriented solid angle of this closed loop by spherical parallel transport (signed area with multiplicity for a crossing curve). Observed transport relative to reference is the inverse of this loop, hence contributes $-2i$ times that angle in the spin exponent. In a tangent chart the oriented area to second order is
$$
 \beta=\frac12\left[\int A\wedge dA+A(R)\wedge d_1(R)\right],\quad
 A(b)=-\int_0^b g_a\,\frac{da}{a},\quad
 d_1(b)=\frac1b\int_0^b A(t)\,dt=-\int_0^b W(a,b)g_a\,da .
$$
The second term is the endpoint triangle. Antisymmetrizing the two radial orders gives $1+(1-b/R)-(1-a/R)$ in the numerator of (1). Both the path and the endpoints need only their linear perturbations. This is the gradient weight of [Lewis, Hall and Challinor, equations (4.14)–(5.3)](https://arxiv.org/abs/1706.02673), with signs fixed here using outward $n$ and the inverse transport. The two screens agree to first order in rotation, although their normals already differ at first order.

This construction compares two linear isometries with the same endpoints. A rotation of an intermediate screen cancels against its inverse. Endpoint changes conjugate the loop, leaving its $SO(2)$ angle unchanged. In particular a coordinate-defined spin connection cannot be set to zero on one path and then discarded on the return path. Equations (3) compute the physical screen map in one convenient chart. Pulling back the same tetrads, source identification, endpoints and reference sky by a coordinate change gives the same loop. Equivalently its background and linear rotations vanish, so under a perturbative coordinate relabeling the quadratic term can acquire only Lie derivatives of zero lower-order rotations. The linear Weyl potential in (1) can be taken as the invariant Bardeen combination. This reasoning keeps the physical observer and the reference source fixed. A reflection reverses all signed angles together.

## 3. What a bundle of rays measures

In the Sachs frame propagate the Jacobi matrix $\mathcal D$ from $(0,I)$ initial position and derivative. Its equation is $\mathcal D''=\mathcal T\mathcal D$ in affine parameter with symmetric optical tidal matrix. The background of the conformal metric is flat. At first order the transverse matrix apart from a scalar identity term is $-H_b/b^2$. This follows from the transverse Hessian of $-\log N$ in (3), since the radial conversion term is scalar. Equivalently it follows from $R_{i0j0}=N\partial_i\partial_j N$ in that metric. In the second iteration of the Jacobi integral equation every new single tidal insertion is symmetric, including frame, position and affine corrections. The skew term in $\mathcal D/R$ is precisely
$$
 \int_{a<b}\frac{(R-b)(b-a)a}{R b^2a^2}[H_b H_a]_\times=J.
$$
Changing the endpoint affine parameter to hit the source sphere affects the connecting vector by a ray component and the evaluated matrix by terms symmetric at this order. Scalar rescalings likewise cannot alter the quadratic skew term. Since the first perturbation is symmetric the skew coefficient is the polar angle to order two. Only noncommuting tidal matrices contribute.

To express the same map on the sky, differentiate $R n_s$ and project onto $u_s^\perp$. The projection between the two tangent planes is the shortest rotation times a symmetric factor with eigenvalues $1,\cos\angle(n_s,u_s)$, differing from identity at second order. Its skew is zero after removing the shortest rotation. The sky differential brought back along the reference arc is $I+\nabla d$ plus a symmetric second-order curvature term (vary the exponential geodesic and integrate its unit-sphere Jacobi equation once). Its skew is $-\omega$. Passing to components in the actual parallel frame rotates by a further $-\beta$. Equating the two computations proves (2). For a surface of constant background conformal emission time the extra first-order radial shift is $\delta R=\int_0^R V_a\,da$. The projected radial derivative contributes $-(u_s-n_s)\otimes\nabla\delta R/R$ tangentially at second order. Since $u_s-n_s=-\nabla\delta R/R$ to first order this term is also symmetric.

[Di Dio, Durrer, Fanizza and Marozzi, equation (3.42), sections 4–5](https://arxiv.org/abs/1905.12573) refer to the rotation of geodesic deviation with respect to parallel axes. In the forward orientation used here this is $J$ for the polar factor. Their coordinate Sachs-basis angle and the **closed** remapping residual are different objects. Even a frame parallel along the whole ray leaves the endpoint comparison to perform. [Carron, Di Dio and Durrer, equations (1.10), (1.14) and (2.2)–(2.3)](https://arxiv.org/abs/2501.04158) use the dominant Hessian product for the image curl and investigate the co-rotation hypothesis. With the sign convention in the question, setting $\beta=-\omega$ forces $J=0$, contrary to a pair of misaligned tidal shears. Neither an extra spin rotation equal to the tidal commutator nor its universal cancellation follows from that commutator.

### Independent check by differentiating the radial ray equation

This check explains why the two-derivative endpoint term in (2) can be missed. Write the direction of **position** at radius $b$ as $\exp_n(d(b))$. Put $T_b=\int_0^b V_a\,da$, and let $\partial_r$ denote a spatial radial derivative at fixed time and a dot a conformal-time derivative. From (3) the perturbed time is $\eta_0-b+T_b$ to first order. With $v$ the radial derivative of the position direction, the unit tangent is $(n_b+bv)/\sqrt{1+b^2|v|^2}$. Project its derivative on $n_b^\perp$. The left side becomes $2v+b D_b v$ through order two and the radial force supplies $b v\,\partial_r V_b$. In sky normal coordinates connection corrections on the left are cubic. Using $b^2 d_1'(b)=-\nabla T_b$ and integrating the equation with the radial Green kernel gives
$$
 d_2(R)=\int_0^R W(b,R)
 [-H_b d_1(b)-T_b\nabla\dot V_b-(\partial_r V_b)\nabla T_b-\nabla V^{[2]}_b]\,db . \tag{4}
$$
Here $V^{[2]}$ is any quadratic term in the optical log lapse, zero when isolating the iterations of its linear part. For the angular term the unit-sphere identity is
$$
 \operatorname{curl}(H_b g_a)=2[H_b H_a]_\times+g_a\wedge g_b ,
$$
from commuting covariant derivatives of a gradient. The curl of the two middle terms in brackets is $\nabla T_b\wedge(dg_b/db)$ along the background cone. Integration by parts gives $\int_0^R b^{-2}\nabla T_b\wedge g_b\,db$ since $W(R,R)=0$ and $g_b=O(b)$ at a regular observer. Finally
$$
 W(b,R)W(a,b)+b^{-2}=\frac{1-(b-a)/R}{ab}.
$$
This gives $\operatorname{curl} d_2/2=J+\beta$ directly. If only the angular kick term in (4) is used on a curved sky, its additional curl is the indicated curvature term alone. If one retains just the leading flat transverse derivatives one obtains $J$ alone for the forward curl half. Equation (1) for the residual remains the same.

## 4. Angular spectra

The answer specifies transfer kernels. Numerical spectra also require a three-dimensional potential spectrum and source spectra, with cosmological parameters and a choice of source visibility. None are numerically fixed on the card. Formulas below can first be used with finite angular and radial resolution, then with convergent moments. Smooth potentials suffice for the geometric argument.

### 4.1. Rotation fields

Use real orthonormal scalar harmonics $Y_i$ (index includes both angular labels), and write $v_i(a)=\int V_aY_i\,d\Omega$. Define
$$
 K^\beta_{kij}(a,b)=
 \frac{1-(b-a)/R}{2ab}\int Y_k\,\nabla Y_i\wedge\nabla Y_j\,d\Omega,
$$
$$
 K^J_{kij}(a,b)= W(b,R)W(a,b)\int Y_k
 [(\nabla^2Y_j)(\nabla^2Y_i)]_\times\,d\Omega,\qquad
 K^\omega=-K^J-K^\beta .                                               \tag{5}
$$
Each field coefficient is $\int_{a<b}\sum_{ij} K^X_{kij}v_i(a)v_j(b)$. Set $K^\omega=-K^J$ instead if using the leading tidal definition. If $\mathbb E[v_i(a)v_j(b)]=\delta_{ij}P_i(a,b)$ and the potential is centered Gaussian, the required $\beta\omega$ and $\beta\beta$ spectra are
$$
 C_L^{XY}=\frac1{2L+1}\sum_{k:\ell_k=L}\sum_{ij}
 \int_{a<b}\int_{c<d} K^X_{kij}(a,b)
 \left[
 K^Y_{kij}(c,d)P_i(a,c)P_j(b,d)
 +K^Y_{kji}(c,d)P_i(a,d)P_j(b,c)
 \right].                                                          \tag{6}
$$
The within-pair contraction vanishes since both kernels vanish for $i=j$. The input $P$ is for $2\Psi$, so it already includes a factor of four. For a non-Gaussian model add the contraction of the same kernels with the connected four-point function. In particular $C^{\beta\omega}=-C^{\beta J}-C^{\beta\beta}$ for the full sphere map. Isotropy and parity invariance imply
$$
 \boxed{C_L^{\beta\kappa}=0}
$$
without Gaussianity at every order considered here. Under parity the two coefficients acquire opposite factors $(-1)^{L+1}$ and $(-1)^L$, respectively. Here $\kappa=-\operatorname{div}d/2$. Without the parity assumption use the same product with $\kappa$ obtained by divergence of $d_1+d_2$ in (4), including any three-point term.

For clarity, in a local Fourier chart with early angular mode $q$, late mode $p=L-q$, the kernels in the flat derivative approximation are
$$
 k_\beta=-\frac{1-(b-a)/R}{2ab}\,(q\wedge p),\qquad
 k_J=\tfrac12 W(b,R)W(a,b)(q\cdot p)(q\wedge p).
$$
The isotropic Limber version (uncorrelated shells with angular covariance $\delta(a-c)P_{V}^{3d}(|q|/a,a)/a^2$) is
$$
 C_L^{XY}\simeq\int_{a<b}\int\frac{d^2q}{(2\pi)^2}
 k_X k_Y\,\frac{P_{V}^{3d}(|q|/a,a)P_{V}^{3d}(|p|/b,b)}{a^2 b^2}.        \tag{7}
$$
Only the direct pairing survives radial ordering. For $X=\beta,Y=\omega_{\rm LL}$ this gives a mixed integrand with sign $q\cdot p$ in the stated conventions, not a constant multiple of $C_L^{\omega\omega}$. Equations (5)–(6) avoid invoking Limber or disregarding curvature.

### 4.2. Spin response and B modes

Let $P_\pm=Q\pm iU$. Use the expansion $P_\pm=\sum(E_{\ell m}\pm i B_{\ell m})\,{}_{\pm2}Y_{\ell m}$, allowing an overall common sign if used in both directions. Define $\mathcal B$ on a pair of spin fields by taking the difference of the two spin projections divided by $2i$. For an isotropic independent primary pure E source put $S_{i,\pm}={}_{\pm2}Y_i$, now with complex harmonics for the spin fields. For a unit scalar harmonic $Y_k$ the two responses are
$$
 R_{\ell m,ki}=\mathcal B_{\ell m}\big[(\mp 2iY_k S_{i,\pm})_\pm\big],\quad
 F_{\ell m,ki}=\mathcal B_{\ell m}\big[(d^C_k\cdot\nabla S_{i,\pm})_\pm\big],
 \qquad d^C_k=\frac{2\,\mathcal J\nabla Y_k}{L(L+1)},                \tag{8}
$$
where $\mathcal J(v_1,v_2)=(-v_2,v_1)$ and derivatives on spin fields include the sky connection. Indeed $\operatorname{curl}\mathcal J\nabla=\Delta$ so $-\operatorname{curl}d^C_k/2=Y_k$ for $L>0$. Set $F=0$ for $L=0$. The curl-plus-spin sector squared contributes
$$
 \frac1{2\ell+1}\sum_{mki}C_{\ell_i}^{EE}
 \left\{|R_{\ell m,ki}|^2 C_L^{\beta\beta}
       +2\operatorname{Re}(R_{\ell m,ki} F_{\ell m,ki}^*) C_L^{\beta\omega}
       +|F_{\ell m,ki}|^2 C_L^{\omega\omega}\right\},                \tag{9}
$$
with $L=\ell_k$. Only the first two terms contain the new phase. The interference sign follows directly by expanding $e^{\mp2i\beta}$.

Equivalently, in the flat sky write $l'=l-L$, $\varphi=\arg l'-\arg l$. The corresponding integrand with measure $d^2L/(2\pi)^2$ is
$$
 4 C_{|l'|}^{EE}\left[
 \cos^2(2\varphi)C_L^{\beta\beta}
 +2\cos(2\varphi)\sin(2\varphi)\frac{L\wedge l'}{L^2} C_L^{\beta\omega}
 +\sin^2(2\varphi)\frac{(L\wedge l')^2}{L^4} C_L^{\omega\omega}
 \right].
$$
In fact $d^C(L)=2i\mathcal J L\,\omega(L)/L^2$, giving amplitudes $-2\cos(2\varphi)$ and $-2(L\wedge l')\sin(2\varphi)/L^2$. Compare [Lewis et al., Appendix B](https://arxiv.org/abs/1706.02673) after converting the curl potential sign. For an isolated constant spin twist one recovers $4\beta^2 C_\ell^{EE}$ at small angle.

### 4.3. Interference when the rotation and gradient use the same lenses

For a field truncated at quadratic lens order the full additional B power relative to remapping alone follows by defining the spin pairs
$$
 D_1=d_1^i\nabla_i P,\qquad
 D_2=d_2^i\nabla_i P+\tfrac12d_1^id_1^j\nabla_i\nabla_j P,\qquad
 (M_\beta P)_\pm=\mp 2i\beta P_\pm .
$$
The covariant Taylor expansion includes the reference phase. Write $(X,Y)_\ell=(2\ell+1)^{-1}\sum_m\mathbb E[\mathcal B_{\ell m}(X)\mathcal B_{\ell m}(Y)^*]$. Through quadratic order in **field**, subtracting the spectra of the two truncated fields gives exactly
$$
 (M_\beta P,M_\beta P)_\ell+
 2\operatorname{Re}(P+D_1+D_2,M_\beta P)_\ell .                     \tag{10}
$$
In particular, for primordial pure E independent of centered Gaussian lenses only terms of fourth lens order remain. For consistent **power** through fourth order for that source one must also include
$$
 2\operatorname{Re}(D_1,M_\beta D_1)_\ell .                         \tag{11}
$$
This accounts for the cubic field product in the exponential times remapping. An unknown cubic pseudoscalar phase times $P$ crossed with $D_1$ has zero expectation by parity of its cross-spectrum with the linear scalar potential. Ordinary remapping terms cancel on subtraction. For parity-symmetric independent source and lenses the gradient part of $d_2$ in (10) similarly gives zero. The remaining terms beyond the first two of (9) come from the Hessian Taylor term and (11). They need not be modeled by independent Gaussian rotation and deflection fields.

Here is an explicit full-sky integral for these last terms. For scalar indices $i,j$ and spin source index $p$, put $u_i(a)=-W(a,R)\nabla Y_i$. Define arrays of B coefficients, using $\mathcal B$ as in (8),
$$
 L_{ip}(a)=\mathcal B(u_i(a)\cdot\nabla S_p),\quad
 H_{ijp}(a,b)=\tfrac12\mathcal B(u_i(a)^r u_j(b)^s\nabla_r\nabla_s S_p),
\quad N_{kip}(a)=\mathcal B(M_{Y_k}(u_i(a)\cdot\nabla S_p)).
$$
With $R_{kp}$ the array in (8) and
$$
 D_{ijk}(a,b)=\int_{c<d}
 [K^\beta_{kij}(c,d)P_i(a,c)P_j(b,d)
 +K^\beta_{kji}(c,d)P_i(a,d)P_j(b,c)]
$$
for real scalar harmonics, add to the first two terms of (9)
$$
 \frac{2}{2\ell+1}\operatorname{Re}
 \sum_{mijkp} C_{\ell_p}^{EE}\int_0^R da\int_0^R db\ D_{ijk}(a,b)
 \left[H_{ijp}(a,b)_{\ell m} R_{kp,\ell m}^*
       +L_{ip}(a)_{\ell m} N_{kjp}(b)_{\ell m}^*\right].            \tag{12}
$$
This is just the contraction $\langle v_i(a)v_j(b)\beta_k\rangle$ using (5). It specifies a numerical recipe without a flat-sky or independent-rotation approximation. For non-independent or non-Gaussian fields one can instead use (10) directly with the joint moments, and (11) for the remap times phase term. For an intrinsic B source one must also retain its interference and, if going beyond the quadratic field, damping and higher phase terms. The statements about complete fourth-order excess power above concern the independent pure E case.

## 5. Falsification tests

Here are two explicit examples with converse behavior. Units have $R=1$. In a tube around the positive $z$ axis take the static exact log lapse
$$
 \log N=-t\sum_{i=1}^2 w(z-z_i)
 \left(b_i^t X+\tfrac12 X^t U_i X\right),\qquad
 X=(x,y)^t,\quad w(z)=\frac{315}{256d}(1-z^2/d^2)_+^4
$$
with $z_1=1/4,z_2=13/20,d=1/10$. Use any smooth transverse cutoff equal to one in the tube. These are weak scalar lenses for small $|t|$. The first-order potential is half the displayed log lapse. The normalized even profile has second moment $d^2/11$. The transverse derivatives on the axis give $g=-t z w b_i$ and $H=-t z^2 w U_i$ on each slab. Self terms vanish. Therefore
$$
 \frac{\beta_2}{t^2}=\frac{1-z_2+z_1}2 b_1\wedge b_2,\qquad
 \frac{J_2}{t^2}=[U_2U_1]_\times
 \left[z_1(1-z_2)(z_2-z_1)-(1-z_2+z_1)d^2/11\right].
$$

* Set $b_i=0$, $U_1=\operatorname{diag}(2,-2)$ and $U_2$ off diagonal with both off-diagonal entries 3 and zero diagonal. The ray is exactly straight and $p$ constant for all $t$. Yet $J_2/t^2=0.20672727\ldots$ and $\omega_2=-J_2$. This disproves universal co-rotation without any numerical inference.
* Set $b_1=(1,0)^t,b_2=(0,1)^t$, $U_i=0$. The phase coefficient is $0.3$ while the tidal commutator is zero. In this case the two-derivative correction to the geometric image rotation matters. No universal pointwise small ratio follows.

[check.py](check.py) integrates the **unexpanded** ray and polarization equations (3) through these finite slabs, a mixed case and a collinear control. It follows four neighboring rays, intersects the source sphere, differentiates with a centered sky stencil, transports the columns back to the observer, and extracts the angle of the inverse polar factor without using (1) or (2) for the measurement. For a tangent vector $p$ the short transport from $u$ to $v$ is $p-(p\cdot v)(u+v)/(1+u\cdot v)$. Averaging opposite amplitudes removes odd powers. [Output](check.txt) reports the measured coefficients and the difference $-\omega-\beta$ against the analytic tidal integral. The ODEs are exact in this optical model. The integration is numerical and serves as a check on signs and normalization. Additional checks compare a spherical triangle with its determinant formula in three initial screens and verify the radial identity and an unequal-shell fourth moment. The analytic examples and transport identity establish the result.

The phase suppression agrees in kind with the multiple-plane comparison in [Fabbian, Calabrese and Carbone, §6.4](https://arxiv.org/abs/1702.03317). The separation of endpoint and ray-basis effects also matters in the [phase-space treatment, §3.2 and equations (3.24)–(3.29)](https://arxiv.org/abs/2103.10639). The gradient phase itself and the usual leading flat-sky rotation spectra are prior work. The contribution here is the explicit common-frame comparison including the lower-derivative curl check, the separating slab examples, and a joint response prescription for the specified remapping. This calculation concerns propagation, distinct from a detection of the curl in sky data.
