# Internal review of the dissipation estimates

The [main proof](proof.md) is analytic. The following tests were performed as part of the same work. No external review is claimed.

### What would invalidate the conclusion?

1. **A length-dependent time boundary term.** The corrected energies are bounded below by zero. Their initial values are at most a constant times $[u(0)^2]$ with constants independent of the heat scale. No estimate is needed on the terminal value. For any fixed solution the data term vanishes after division by $T$. There is no assertion of uniform convergence in the initial data.
2. **Using a different scale at each time.** The heat inequality is integrated with $S$ fixed. A maximum of $sJ(s)$ is taken for the entire interval. Allowing $S=S(t)$ during differentiation would introduce an uncontrolled term. The maximizing scale need not converge as $T$ grows.
3. **Curvature of the general flux.** For an affine function added to $F$, the commutator $R$ is unchanged. The mean transport of $\Phi(w)$ contributed by the linear term integrates to zero. For a nonquadratic flux, the term $F''(U)w^2$ in $R_s-R_{xx}$ is essential. Omitting the term with $\phi''$ prematurely also breaks the regularized identity. The numerical test uses $F(z)=z^2/2+z^4/20$ and records a nonzero difference when this last term is deleted.
4. **Modes above and below the instability cutoff.** For $k^2<1$ the multiplier $e^{-2Sk^2}$ is larger than $e^{-2S}$ but $k^2-1$ is negative. For $k^2>1$ both comparisons reverse. At $k^2=1$ equality holds. This verifies the signed spectral estimate even for an arbitrary mixture of long and short waves.
5. **Incorrect heat normalization.** As an independent derivation of (6), differentiate $P_{s-r}((P_r g)^2)$ with respect to $r$ and integrate from zero to $s$. This gives
$$
 P_s(g^2)-(P_s g)^2=2\int_0^s P_{s-r}((\partial_xP_r g)^2)\,dr.
$$
Apply the same formula inside the integrand to $\partial_xP_r g$, and once more to its smoothed derivative. The three extracted terms have factors $2s,(2s)^2/2!,(2s)^3/3!$. The final remainder is a positive integral. This argument uses only the heat semigroup on the circle.
6. **The gain at a stationary scale.** For $w=e^{-s}\cos x$, the normalized cubic is $4e^{-3s}/(3\pi)$. The peak is $s=1/3$, $J_1=J/2$, $J_2=J$. Here the last Cauchy–Schwarz step is an equality. Thus the factor $67/54$ for these three projections cannot be increased just by applying the same scale identity to arbitrary profiles. A sine profile is a test of that lemma alone. For a constant profile the proof skips the stationary-scale step. At arbitrary small $s$ the projection gain for the same sine tends to one.
7. **Measurable coefficients.** The fluxes are convolved after forming $a u_x,b u_{xx}$. Estimating spatial derivatives of mollified coefficients would spoil uniformity. The mollified constitutive flux differs by an $L^2$ error controlled by convexity. Convergence is taken with fixed $S$ first. The maximum is then formed for the limiting fields.
8. **Compact-window proof.** Substituting $v_t=(Af-A(u u_x))_x$ and $R_t=2A(w(f-u u_x))$ directly into $I'$ gives (W) after one integration by parts. In particular the $q^2$ term has a positive sign. The second numerical test differentiates the finite probability average directly, including the time derivative of $U$, and detects deletion of that term. A positive floor $K^2$ avoids division by vanishing variance.

### What was checked with software?

[check.py](check.py) verifies exact identities for Gaussian moments, the constant arithmetic, an enclosure for $e$, and the last compact-window estimates. [crosscheck.py](crosscheck.py) uses finite Fourier profiles at three periods and an explicit symmetric window quadrature. Only the stated finite checks are numerical. The script does not compute a general solution, locate every possible heat maximum or certify a PDE by simulation.

### Scope and attribution

The qualitative claim follows directly from [IKX, p. 5](https://arxiv.org/pdf/2611.04134#page=5). The constants in Section 6 are derived comparisons. The maximum of the actual dissipation is unknown here. The [listed earlier contribution](https://github.com/fykuang02/PC-1145/tree/v1) gives a different sufficient condition. The [energy problem](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/225-kuramoto-sivashinsky-energy-density.md) remains outside the conclusion.
