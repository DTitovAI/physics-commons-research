# Checks and reproduction

Use Python 3 with the standard library. In this folder run

    python3 -IB check.py
    python3 -IB stress.py

Compare with [check_output.txt](check_output.txt) and [stress_output.txt](stress_output.txt). There is no platform checker. The continuum arguments are in [proof.md](proof.md).

## Algebra and moments

[check.py](check.py) expands all Hermitian parts of the four-Pauli product, both connection generators and trace-free metric perturbations on a tangent plane. The ADM contraction is checked against each symmetric first metric jet and each possible coordinate normal. The spin matrices have entries in Gaussian integers, with small exactly representable binary factors in these tests.

For the radiation cut, use $w=x^\alpha\nabla x_j$ with monomials through total degree four on the unit sphere. For each coordinate $x_i$ compare
$$
 \langle x_i\,\mathrm{div}w\rangle,\qquad
 \langle w\cdot\nabla x_i\rangle,\qquad
 \mathrm{div}w=\alpha_j x^{\alpha-e_j}-(|\alpha|+2)x_j x^\alpha .
$$
The last equality uses $\nabla x_i\cdot\nabla x_j=\delta_{ij}-x_i x_j$ and $\Delta x_j=-2x_j$. A zero coefficient omits its term. The normalized moment is zero for odd coordinate powers, otherwise $\prod_i(\alpha_i-1)!!/(|\alpha|+1)!!$, obtained for example by separating the radius of a three-dimensional normal vector. The two expressions cancel for all 315 choices in rational arithmetic. Dropping the normal connection breaks 54 tests. This includes all three axes and tests terms canceling before any field equation for the shift is used. The remaining tests check the square, pointwise boost rule and spherical calibration.

## A separate finite-dimensional calculation

[stress.py](stress.py) works directly with the chiral differential expression. Put $z=x_3$, $\sigma_3\chi_\tau=\tau\chi_\tau$, $|\chi_\tau|=1$, $\tau=\pm1$. Use the smooth sections $f(z)u_{\chi_\tau}$ for polynomials of degree less than $d$. In these trials the two sectors decouple by rotations. With $Z=\zeta(z)dz$ on the round normalized sphere, Pauli multiplication gives $\sigma(dz)u_{\chi_\tau}=(\tau+z)v_{\chi_\tau}$. Therefore set
$$
 T_\tau f=f+(\tau+z)(f'+\zeta f/2),\quad p_\pm=(1\pm \tau z)/2.
$$
For $W=1/b$ the numerator and norm are
$$
 R\langle W p_-|T_\tau f|^2-cp_+|f|^2\rangle,\qquad
 2\langle Wp_+|f|^2\rangle ,
 \qquad \langle g\rangle=\tfrac12\int_{-1}^1 g(z)dz .
$$
Build the two polynomial Gram matrices by exact moments. For a trial value $t$ test positive definiteness of the numerator minus $t$ times the norm using exact rational pivots. Bisection on $[-4,4]$ for 44 steps encloses the smallest compressed eigenvalue within $2^{-41}$. Displayed midpoints are rounded. Only the finite spaces have these brackets.

1. The unit Euclidean sphere has $W=c=1$ and $\zeta=0$. Both sectors contain exact zero modes.
2. For the quadrupole of §5 after the boost use $W=1$, $c=Y/10$, $\zeta=0$. The one-column value stays at $1/2$. Enlarging to $d=3,6$ lowers both values. This also tests the variational direction in §5. These are boundary tests of the formulas. No particular cutoff for the collar energy condition at finite deformation is needed or asserted.
3. For $W=1$, $c=0$, $\zeta=\tau_0$ small and constant, divide the sector splitting by $2\tau_0$. The slope approaches $1/3$.
4. On a family of model cuts put $m=2+3z/5$, $w=9\nabla z/10$, $W=1+(4+3z)/R$, $c=1$, $\zeta=9/(10R)$. This realizes (11) to the stated order, with $m$-average $2$ and third dipole $1/5$. The two limiting predictions are $1.8,2.2$. Suppressing $\zeta$ gives $1.5,2.5$. This test uses the freedom in the asymptotic surface coefficients and does not claim an exact vacuum solution with this shift and zero shear.

No finite truncation proves full spectral positivity, a gap for all surfaces, or the asymptotic formulas. The proof uses the boundary identity, the unperturbed round gap and the perturbation estimate.
