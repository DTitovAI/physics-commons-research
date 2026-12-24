# Internal attempts to falsify the claims

The target is a positive trace threshold for **every** compact positive-time smear in one phase. The weaker test asks for **one** nonzero centered vector with a positive exponential rate. The vulnerable steps are invisibility of an infinite tail, the massless orbit, the coefficient in (4), and the passage from an estimated tail to a positive mass.

## Invisible shells and the origin

* Projection onto $k=0$ alone fails for a spatial derivative of a test. The proof requires one fixed nontrivial restriction and finds it by Fourier uniqueness. Positivity rules out cancellation between different masses. The argument excludes accumulations at zero even when the test itself has zero integral.
* A centered scalar can carry a massless shell despite having no vector in $\ker H$. Part I §5 gives this failure explicitly. The stress hypothesis is used on the entire punctured cone. At $p=0$ centering and uniqueness are separate requirements.
* An isolated pole can be killed even with a translation-generating stress. The rate at the edge of the remaining continuum is $2m$ by nonzero weights arbitrarily close above it. No atom at $2m$ is necessary. The compact division proof uses the time half-space below the support. A single value of the transform at one momentum would not justify it.
* The sufficiency construction in §6 uses the **sum of inverse masses**, with dimensions of length. A summable inverse squared mass alone would incorrectly allow every positive integer mass. The eight convolutions per coordinate compensate the polynomial growth in every Fourier direction.

## Independent coefficient and sign checks

As a second derivation, take a single shell $m>0$ and put $y=am$. Substituting $E=m\cosh v$ in Part II and integrating by parts gives $F_0=(m/a)K_1(y)$, $F_1=3(m/a)^2K_2(y)$ and $F_2=15(m/a)^3K_3(y)$. Here $K_j(y)=\int_0^\infty e^{-y\cosh v}\cosh(jv)\,dv$. Differentiating $y^j K_j$ gives $-y^j K_{j-1}$ by the same integration by parts. Thus
$$
 \int_y^\infty (x^4-y^2x^2)K_1(x)\,dx=2y^3K_3(y).
$$
The factors $9$, $2$ and $15$ yield $6/5$. Removing $-y^2x^2$ would leave an additional $y^4K_2(y)$, invalidating that coefficient. The mass-zero tensor contribution to $P$ explains why a total equality is unsafe. The negative sign in $B$ also follows directly from the ratio $-|\mathbf p|^2/(3s)$ of the scalar energy polarization to the trace.

For a unit mass the ratio (8) on one shell is $K_1(a)/K_2(a)$, which approaches one from below. For the gapless example $d\alpha=ds$ on $(0,\infty)$, rescaling gives $G(a)$ proportional to $a^{-8}$ and $B(a)=G(a)/4$. Hence (8) gives $4/a\to0$. This scale-invariant example is only a check of the formula.

## Stress data and finite checks

The first spectral example deliberately lacks a translation charge. The canonical free tensor restores it but its trace has the wrong leading ultraviolet form for YM-D7. The conformally improved spectator model retains a base trace coefficient, but at exactly zero spectator mass the added trace disappears. This is why the final assertion only concerns arbitrarily small **positive** edges in enlarged theories. In Part IV a rank defect causes no problem because all required differences belong to the derivative span. At no point are fractional tensor charges assigned to fields.

* [shells.py](shells.py) samples the multiplier, finite products and sign-transition polynomial. This cannot prove infinite-product convergence.
* [tails.py](tails.py) integrates time first, replacing the two weighted tails by elementary polynomials in inverse energy. It then compares them with the separate momentum integrals for 16 pairs. The $10^{-10}$ tolerances are numerical controls, without rigorous quadrature enclosures.
* [matching.py](matching.py) checks the ultraviolet prefactor in rational arithmetic and a numerical three-component table after adding eight small masses. A separate dependent polynomial example checks integer multiplicities at 101 parameters. The toy example tests the algebra of matching and is distinct from the free-field tensor kernels.

The conclusions do not use numerical extrapolation. No external expert review is claimed.
