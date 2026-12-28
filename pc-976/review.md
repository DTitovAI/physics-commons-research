# Internal attempts to falsify the prescription

The review concerns the [proof](proof.md) on the domain of §1. All checks below are internal.

## What would invalidate the claim?

- A missing normal-frame factor would leave scalar readings dependent on how the surface is filled. Point-dependent boosts also differentiate the spinors. Section 2 uses $Z+df$ and the plus trace weight $e^{-f/2}$ to cancel that derivative. Removing the weight from $N$ spoils invariance even for a constant boost.
- The completion in (6) gives an **upper** bound on the flux for a fixed plus trace. Positivity follows only after showing that a nonnegative flux exists for every trace. For this reason §3 treats both the kernel and the adjoint kernel. The adjoint reverses $K$ and changes the prescribed grading. Both homogeneous problems charge the remaining component with the same strictly positive $B$. The argument fails if one reverses just the grading.
- The sign of $A$ could have entered through the elliptic estimate. Its contribution in (1) is of order zero. Equations (5)–(6) use only $B>0$ for the homogeneous problems. In collapsing dust, a degree-two deformation has both signs of $A$ at first order and still lies in the domain. At $B=0$ no continuation is asserted.
- Zero momentum in a Cartesian flat slice would be too weak a check. Two independent parallel spacetime spinors, their injective plus projection and boost covariance yield zero for every admissible Minkowski filling. Only the vanishing of the entire matrix invokes a full parallel basis in the converse.
- Choosing two low modes can conceal a loss of direction if one diagonalizes each matrix independently. Sections 6–8 fix the reference columns **before** diagonalization and compute the polarized matrix in their projected polar frame. The third eigenvalue supplies the gap. The first two may coincide. A coincidence at the second and third levels on a finite surface leaves the external axes dependent on a tie choice.

## Independent reconstructions

**Null cut.** Instead of the boundary flux, expand (9) on $u_\chi$ itself at the round pair. The first-order contribution from $b^{-1}$ is $(2m-\mathrm{div}w)|v_\chi|^2$. The real connection cross term is $w\cdot\nabla(\xi\cdot x)/2$. Those are exactly the two leading terms of the flux after the shear cancellation in §8. Equivalently, for a single dipole $w=\alpha\nabla x_j$ the shift in the averaged diagonal is $-\alpha\xi_j/3$ from the weight and $+\alpha\xi_j/3$ from $T$. With the latter dropped one reads the false momentum $P_j+\alpha/3$. The polynomial tests include both signs and a nonzero prescribed momentum. A vanishing-shift test would have missed this error.

**Frame convention.** For the mass aspect $m=M_0/[\Gamma(1-vx_3)]^3$ with $\Gamma=(1-v^2)^{-1/2}$, $|v|<1$, the integral in §8 gives $(\Gamma M_0,0,0,v\Gamma M_0)$. Indeed $\langle(1-vz)^{-2}\rangle=(1-v^2)^{-1}$, differentiation gives $\langle z(1-vz)^{-3}\rangle=v(1-v^2)^{-2}$ and addition gives the zeroth moment $(1-v^2)^{-2}$. Thus the determinant is $M_0^2$. The opposite sign of the dipole would not be detected by the determinant alone.

**Local normalization.** Equation (5) integrated over a small ball with $K(p)=0$ gives the time and space components of the matter current through order three in the radius. For homogeneous matter the coefficient $4\pi\rho/3$ agrees with the round flat-slice value $a^2/2$ because $8\pi\rho=3a^2$. The latter example uses a different, cosmological slicing. No vacuum coefficient is deduced.

**Novelty control.** The inequality is already available in Reall. On round symmetry orbits the spherical answer is known. A pure quadrupole changes neither the constant nor the dipole of $A$. The perturbed two-plane nevertheless lowers both low values by a controlled amount in §5. This distinguishes the new selection from the particular unchanged two-spinor space there. The [source comparison](sources.md) is not a proof of first discovery.

## Review priorities

Please check the spin and adjoint conventions in §3, the geometric realization and comparison in §5, the uniform projection error in §6, and the Bondi dipole and shear signs in §8. The [finite calculations](tests.md) have no role as a certification of the infinite-dimensional spectrum. The result is a proposal for the specific construction requested, with strict inward convergence, compatible filling for positivity, explicit calibration and the stated asymptotic regimes. It leaves open the stronger universal definition question.
