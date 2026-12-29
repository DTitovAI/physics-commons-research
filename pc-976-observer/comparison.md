# A test against the explicit Bergqvist family

## 1. Which comparison survives calibration?

G. Bergqvist, [Classical and Quantum Gravity 9 (1992), 1917–1922](https://doi.org/10.1088/0264-9381/9/8/012), already gave infinitely many prescriptions with positivity and important flat, spherical and asymptotic properties. The comparison here is limited to his explicit equations (9)–(10) in Corollary 3, using (1)–(4) and (8) for normalization. When the outgoing shear vanishes, the adjustable term in (10) vanishes for the entire family. The resulting equations are the Dougan–Mason propagation equations. See also the conjugate convention of [Reall, (28)–(32), (35)–(36)](https://arxiv.org/pdf/2410.11956#page=13).

On a time-symmetric round cap of area radius one with outward areal derivative $\kappa=1/2$, formula (5) of [P] and rule U of [U] give $1/2$. The family just described gives $3/8$. The [calibration](round.md) also gives $3/8$. Consequently the round comparison for the old rule cannot distinguish the calibrated rule. Here is a separate test, using only shear-free surfaces, so the arbitrary constant multiplying the shear plays no role.

**Proposition.** Take the small analytic nonround deformation of the unit sphere in [§2 of the crossing examples](switches.md), normalized to area $4\pi$. Keep the metric $\gamma$ fixed and vary $h=\kappa\gamma$, $K_T=0$, $Z=0$, for sufficiently small $\kappa>0$. The ratio of the Bergqvist mass to the calibrated mass is strictly increasing as a function of $\kappa^2$. Thus the two can agree at most once on this interval. The collar construction there realizes the test on smooth strict dominant-energy fillings. The same test works after (G2) of [the observer note](geometry.md), since $Z_c=0$ and balancing is the identity.

## 2. The spinors and their normalization

Use $\Gamma=\sigma_3$, $c_1=-i\sigma_2$, $c_2=i\sigma_1$. In this frame $c_1-i c_2$ has just the entry 2 in position $(2,1)$. The off-diagonal block from the second line to the first in $D$ is $D_-=-\nabla_1+i\nabla_2$ and $D_+=D_-^*$. With $\mathcal A_a=\nabla_a+\kappa c_a/2$, the holomorphic condition $(\mathcal A_1-i\mathcal A_2)(u,v)=0$ is
$$
 (\nabla_1-i\nabla_2)u=0,\qquad D_-v=\kappa u. \tag{C1}
$$
In null notation take the future normals $(n\pm\nu)/\sqrt2$ and complex tangent $(e_1-i e_2)/\sqrt2$. Then $\rho'=-\rho=\kappa/\sqrt2$. The two equations are the shear-free pair (29b),(29a) of Reall, with the first component in the twistor line. Conjugating the dyad convention interchanges the corresponding lines and conjugates the Hermitian calculation below. There is no normal connection term. The first component of $\nabla_1 u+c_1 D u/2$ is $(\nabla_1-i\nabla_2)u/2$. Thus this first equation is the chiral twistor constraint.

The space of such $u$ has complex dimension two. For example under the conformal change $\gamma=e^{2a}\omega$ from the unit round metric the chiral twistor solutions are the images of the round ones with multiplier $e^{a/2}$ under the isometric spin identification. This follows by inserting the connection change $-\tfrac12 c(X)c(da)-\tfrac12 X(a)$ and $D_\gamma(e^{a/2}u)=e^{-a/2}(D_\omega u+c(da)u)$ in the twistor equation. On the round sphere the twistor square $(D_\omega^2-1)/2$ gives dimension two in either line by the $\pm1$ eigenspaces. Positive Gauss curvature persists, so $D_-$ is invertible by Lichnerowicz and the adjoint equation.

For a basis $u_i$ of the first components set $w_i=D_-^{-1}u_i$. The propagated columns are $\psi_i=(u_i,\kappa w_i)$. Their pointwise determinant is $\kappa d$, where $d$ is independent of both the location and $\kappa$. Indeed the connection preserves the spin area form, so (C1) makes the determinant a holomorphic function on a compact sphere. At the round metric use the chiral projections of an orthonormal pair of parallel Euclidean spinors at slope one. Then $|d|=1$. Conformal transport of $u_i$ and continuity of the elliptic inverse in smooth norms keep $d\ne0$ for small deformations. We exclude $\kappa=0$ where this normalization degenerates.

Write $U,V$ for the Gram matrices of $u_i,w_i$ using area averages. For $F=D-\kappa I$, the first component of $F\psi_i$ vanishes. Its other component is $D_+u_i-\kappa^2 w_i$, so by adjointness the matrix of averaged pairings is $\kappa(U-\kappa^2 V)$. Independently, in Bergqvist's (8) eliminate the term constrained by (9), then integrate the angular derivative by parts and apply the conjugate constraint. The two remaining weights are $\rho'$ and $\rho$ on the squared norms of the two respective components, as in Reall (36). With the factor $1/(4\pi)$ and area $4\pi$, polarization gives the momentum matrix $\kappa(U-\kappa^2V)/\sqrt2$ up to the conjugate convention. The inverse spin area forms in (3)–(4) use the **pointwise** determinant. Their contraction gives twice the determinant of the momentum matrix divided by $|\kappa d|^2$. Thus
$$
 m_{\rm B}^2=\frac{\det(U-\kappa^2 V)}{|d|^2}. \tag{C2}
$$
Both numerator and denominator acquire the same factor under any constant change of the two columns. In the round reference basis $U=V=I/2$ by averaging the two chiral projectors. This reproduces $(1-\kappa^2)/2$ for $0<\kappa<1$.

## 3. Strict separation of the functions

Let $\lambda$ be the first positive intrinsic Dirac eigenvalue of $\gamma$. The first pair of $F$ has value $\lambda-\kappa$ and this is its smallest modulus. The residual cap is inactive by contraction. Thus $s=\lambda$ and $m_{\rm cal}=(\lambda^2-\kappa^2)/2$ by the calibrated formula. The inverse Dirac bound gives $0<V\le\lambda^{-2}U$. Equality in any nonzero direction would give a nonzero chiral twistor satisfying $D^2 u=\lambda^2u$. The twistor identity $\mathcal T^*\mathcal T=(D^2-K_\gamma)/2$ forces $(\lambda^2-K_\gamma)u=0$. The analytic curvature is nonconstant, so this is impossible. Consequently both eigenvalues $\mu_i$ of $U^{-1/2}VU^{-1/2}$ belong to $(0,\lambda^{-2})$. For $x=\kappa^2$,
$$
 \frac{d}{dx}\log\frac{m_{\rm B}^2}{m_{\rm cal}^2}
 =\frac{2}{\lambda^2-x}-\sum_{i=1}^2\frac{\mu_i}{1-\mu_i x}>0 .
$$
This proves the proposition. This comparison neither classifies the other possible propagation laws nor claims priority for the spherical checks. The earlier quadrupole example in [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352) concerned a different measurement.

[Algebra controls](comparison.py) verify the Clifford signs, determinant scaling and the two-factor comparison on test inputs. They do not infer a geometric spectrum.
