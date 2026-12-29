# Part III. Which boundary readings pass the shell test?

This is a test of the two normalized spinorial readings of [#14319, §2 of the calibration note](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/choice.md) in a common domain. We use a single supplied observer, the time normal. The law under test is constancy through the specified scalar-flat parallel shells with ADM normalization, as in [Part I](proof.md). Its physical choice is additional to the conditions of PC-976.

Take a sphere of radius $R$ and outward shape form $p\gamma/R$ in a time-symmetric slice. Put $p=1-\epsilon f$ with fixed smooth real $f>0$. These data admit the smooth fillings of [Part II, §5](rigidity.md). With average measure on the unit sphere let $\bar f=\langle f\rangle$, $f_\ell$ be the full degree-$\ell$ projection, $\lambda_\ell=\ell(\ell+1)$ and $\|f_\ell\|^2=\langle f_\ell^2\rangle$.

**Claim.** For both calibrated readings, including every interpolation parameter of the residual rule, the energy $E_{\rm sp}$ equals the mass on these data for sufficiently small $\epsilon>0$, and
$$
 \frac{\mathcal M-E_{\rm sp}}R
  =\epsilon^2\sum_{\ell\ge1}
  \frac{\lambda_\ell+2}{2\lambda_\ell(1+\lambda_\ell)}
        \|f_\ell\|^2+O_f(\epsilon^3). \tag{16}
$$
In particular the readings agree to first order and differ strictly to second order for every nonconstant profile. For $f=1+\tfrac12\cos\theta$ the coefficient is $1/36$.

## 1. The doublet

In a Cartesian spin frame on the unit sphere the signed dimensionless operator is
$$
 RF=RD_S-pI=F_0+\epsilon f I,\qquad
 F_0=\boldsymbol{\sigma}\cdot\mathbf L,\qquad
 \mathbf L=-i\,\omega\times\nabla_\sigma .
$$
Here $\boldsymbol{\sigma}$ denotes Pauli matrices, $\omega$ the unit position and $\sigma$ the unit sphere metric. Indeed in the ambient parallel trivialization the contracted derivative at $p=1$ is $-\sigma_\omega\sum_a\sigma_{e_a}\partial_{e_a}$ on the unit surface by [the definitions in #14319](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/proof.md). The Pauli identity gives the stated sign. The commutation relations for $\mathbf L$ give $F_0^2+F_0=-\Delta_\sigma I$. Thus the kernel consists precisely of the two constants and the other eigenvalues have modulus at least one. These are the central labels from #14319, continued from the Euclidean sphere.

The antiunitary $J_c=i\sigma_2$ followed by complex conjugation squares to $-1$ and commutes with the operator since it reverses both spin and orbital angular momentum. Thus the perturbed isolated doublet is still a single eigenvalue $x$ with multiplicity two. For an average-normalized spinor $\psi$ in it, the columns $\psi,J_c\psi$ have pointwise determinant of modulus $|\psi|^2$. Their averaged determinant modulus is $d=1$, so the scale in #14319 is exactly one.

For clarity the signed scalar response in this range is $x-x^2/2$. The residual rule uses the same response if the signed levels are no greater than the respective dimensionless residuals $v_j^{\rm res}=\sqrt{2}R s_j(\mathcal A)$, where $\mathcal A$ is the tangential spin connection in #14319 and $s_j$ are its increasing singular values. Contraction gives $\|F\varphi\|^2\le2\|\mathcal A\varphi\|^2$, so the two smallest singular values of $RF$, both $|x|$, obey that bound by min–max. Here $0<x<1$ for small positive $\epsilon$ by the expansion below. Thus both energy matrices are $R(x-x^2/2)I$ regardless of interpolation. The half trace and square root of determinant coincide.

## 2. Resolving the second variation

Let $\Pi$ project onto constant spinors. Eliminate the orthogonal complement in the eigenvalue equation. Its block is uniformly invertible for small $\epsilon$ and $x=O(\epsilon)$ by the gap, so the effective matrix on constants is
$$
 \epsilon\bar f I-\epsilon^2\Pi f(F_0|_{\Pi^\perp})^{-1}(I-\Pi)f\Pi+O_f(\epsilon^3).
$$
On degree $\ell\ge1$ the inverse is $(F_0+I)/\lambda_\ell$. Cross-degrees vanish. For each real $f_\ell$, $\langle f_\ell\mathbf L f_\ell\rangle=0$ by integration of a rotation derivative. Hence
$$
 x=\epsilon\bar f-\epsilon^2\sum_{\ell\ge1}\frac{\|f_\ell\|^2}{\lambda_\ell}+O_f(\epsilon^3).
$$
Inserting $x$ into $x-x^2/2$ and subtracting from [Chen's exact law](proof.md),
$$
 \mathcal M/R=\epsilon\bar f-\frac{\epsilon^2}{2}
 \left(\bar f^2+\sum_{\ell\ge1}\frac{\|f_\ell\|^2}{1+\lambda_\ell}\right),
$$
gives (16). The displayed dipole has $\|f_1\|^2=1/12$ and $\lambda_1=2$.

## 3. An exact information obstruction

For each sufficiently small nonconstant perturbation above, also consider **constant** data $p'=1-x$. The same $R$, signed pair $(x,x)$ and normalization $d=1$ occur exactly, with smooth nonnegative-scalar-curvature fill-ins on both sides of the comparison. For the constant data (8) gives exactly $R(x-x^2/2)$. For the nonconstant data (16) gives a strictly larger continuation mass. Consequently **no function whatsoever** of the radius, the two signed levels and that normalization can reproduce the prescribed shell law throughout this class. This statement does not include arbitrary extra information from eigenfunctions or the residuals as independent inputs. The residual family in #14319 is covered separately by §1.

The original weak-field slope survives. The new obstruction appears at the next order and is conditional on the continuation law. It gives no failure of a previously proved limit, sign or flat-space statement in #14319.
