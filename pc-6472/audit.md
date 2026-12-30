# PC-6472 · internal attempts to break the argument

Read [proof.md](proof.md) for the statements and notation. These are author-side checks. There is no external verdict here.

## Which question is addressed?

The [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6472) permits a specified class and offers several forms of an answer. We choose a dynamical matching rule. We must check the past-expansion and length hypothesis, derive both metric and matter data at the finite end, and identify the state entering inflation even in a larger spacetime. Sections 3–5 derive the allowed histories and the expansion test. Sections 6–9 establish the gluing, the entry state, exit and the complete embedding. Section 11 asks what happens without fixing the first mass. Section 10 is additional. A probability measure, quantum creation and a general theory of nonhomogeneous initial conditions are outside the claim.

## Failure tests

1. **Is the answer an input?** Both tails are dynamically allowed. Even the two field values and the limiting equation of state $w=-1$ at the join agree in the two examples of §8. The remote parent selects one incoming orbit from the sign pair. The regularity test then distinguishes two outgoing orbits. Omitting the parent condition allows the reversed history and the constant solution if low curvature is also dropped. The choice of parent regime and regular passage are substantive physical inputs.
2. **Could nonanalytic corrections evade the power series?** Equation (2) applies first to arbitrary real regular solutions. For two solutions with the same slope, the weighted sup norm of their difference is at most a constant times $\delta$ times itself. This excludes invisible flat functions in addition to powers. The Jordan issue in §11 is harmless even for coincident roots across the two different blocks.
3. **Did normalization fix the sign by hand?** Changing the lengths of flat spatial rulers rescales $C$ by a positive factor only. The physical future is fixed. A transverse tangent pairs with the tangent to the null generator with fixed negative sign in (4). Ricci continuity fixes the remaining ratio of scales after normalization. The two scalar equations of state differ at the far child end, independently of this normalization.
4. **Check the fragile sign directly from the metric.** Follow a constant-$\zeta$ radial null geodesic on the normalized child, taking $du/d\lambda=H$. For signed slope $d=\pm1$, (3) and Raychaudhuri give
   $H=1-u^2/4-2Bd^3u^3/3+O(u^4)$ and $R=1+\zeta u-u^2/4-Bd^3u^3/3+O(u^4)$. The round light pencil is shear-free. Its null Ricci curvature is $-2R^{-1}d^2R/d\lambda^2$, by the angular Jacobi equation (also the warped product Ricci formula). Inserting $d/d\lambda=H\partial_u$ gives
   $d^2R/d\lambda^2=-1/2-(2Bd^3+\zeta/2)u+O(u^2)$. Thus Ricci is $1+4Bd^3u+O(u^2)$, with the $\zeta$ terms cancelling. Replacing affine differentiation by $\partial_u^2$ would give a spurious dependence on $\zeta$. This check recovers the sign test without differentiating the stress tensor.
5. **Try a different identification.** A constant shift fails the angular connection test unless zero. For a spherical harmonic of degree $j$ the traced equation is $(2-j(j+1))q_j=0$. Only degree one survives and those modes satisfy the untraced equation. They are exactly translations of the origin. Distinct radial endpoints cannot be identified by a quotient without identifying open interior patches too.
6. **Try reflecting even though gradients jump.** Reflection really does give a weak solution. A spacelike junction calculation would incorrectly reject it by demanding the normal derivative instead of the null flux. It fails the $C^3$ metric test because $B>0$. When $B=0$ this particular argument cannot decide. The example of §11 shows that the derivative test alone can also lose information with a changed mass.
7. **Vary the exponent.** For $0<\rho<1$ bounded null Ricci removes the first mode too. For $1<\rho<2$ a nonzero amplitude gives null Ricci tending to zero. At $\rho=3/2$ a linear zero on one side cannot extend as a nonnegative differentiable function with nonzero derivative on both sides. For $3/2<\rho<2$ the first derivative can match, while the quadratic bound fails. At $\rho=2$ the stronger proof fails because $O(a^2)$ is then compatible with a free amplitude. The upper endpoint is excluded.
8. **Try data entering from outside the parent.** The parent alone contains no full compact Cauchy sphere. Extending the smooth difference in §10 before translating to spatial infinity is essential. The complete cylinder evolution at $t=\pi/2$ supplies regularity even at the missing point of the $t=0$ slice. Without this step, decay of a translated smooth difference on an isolated flat patch would have no justification.

## What the finite computation actually checks

[check.py](check.py) forms jets of the two fields using the original Klein–Gordon equations. It computes $H^2$ by Raychaudhuri and evaluates the potential with its closed primitive. The Friedmann constraint is saved for a residual check. This reverses the elimination used in (1). The analytic example uses $\sqrt3$ for the negative tail. The jet cases instead use $5/3$ for that tail to keep every operation rational. The two limiting equations of state 0 and $1/3$ of the analytic example follow by substitution of the exact squares 3 and 4. The tests also verify signs, exponents, the nonvanishing reflected jump, and the cylinder identity on a finite grid. No finite sample proves uniqueness, global existence, a Hadamard property or priority.
## Cross-check in a different clock

[The observer test](observer.md) solves the local problem in unsigned affine distance and then restores physical time orientation. [The rational calculation](observer.py) constructs the series directly from the affine equations including the focusing equation. It keeps a separate Friedmann constraint residual. It runs 150 expansions through order eight in the local variable, with signed amplitudes and five exponents. The exponent two is an excluded-endpoint check. It also checks 24 equal-energy reflected pairs and shows that reversing the sign of the incoming derivative would pick the wrong continuation. The two calculations share the physical equations and potential but no power-series implementation.

Two discarded preliminary tests are worth recording. The coefficient at order three in $A/h$ is $-\ell''(0)c^3/24$, whereas $-c^2/12$ belongs to order three in $A$. The corrected test checks both. A monotone approach of the pressure ratio to its limit also fails as a numerical diagnostic. No such assumption occurs in the proof.

## Global behavior and a late-time check

For either rolling sign one can check the slow tail directly. In the notation of §4 let $U_y=yv_y$. Then

$$
 U_y'=v_y^2+K(yb_y-U_y),\qquad yb_y\longrightarrow 2.
$$

Indeed $p$ is bounded, $y\to\infty$, $v_y\to0$, and $K$ stays bounded below by a positive constant. Tracking the forcing $yb_y+v_y^2/K$ gives $U_y\to2$. Integrating $(y^2)'=2U_y$ yields $y^2/z\to4$, hence $zv_y^2\to1$. For the explicit hyperbolic tangent example only, $|x|$ grows at least linearly at large $z$ and the error in $b_x$ relative to its signed limit is exponentially small. The integrating factor gives exponential decay of the corresponding error in $v_x$ as well (a smaller exponent suffices). Thus on each branch of this example

$$
 \lim_{z\to\infty} z(w-w_\infty)=1/3.
$$

This is a convergence statement. It does not require the error to decrease at every intermediate epoch. The $1/3$ here is a coefficient of the correction on **both** branches, distinct from the positive branch's limiting pressure ratio.

[The integration diagnostic](trajectory.py) uses the actual $\sqrt3,2$ example with $|C|=P=1$. Independently evolve $r=\dot X/\sqrt V$, $W=H/\sqrt V=\sqrt{(1+|r|^2/2)/3}$ by

$$
 X'=r/W,\qquad r'=-3r+b/W+(b\cdot X')r/2.
$$

Integrate the log Hubble derivative separately to check the constraint. Start with the quadratic germ and integrate by fourth-order Runge–Kutta, moving the starting point from $z=-12$ to $-18$ while reducing the step from $1/32$ to $1/256$. The two early lengths at $z=-1$ include the initial tails $a+a^3/12$ and $a-a^3/12$ up to errors of order $a^4$ at the start, from §5 and (3). For the selected child, the last grid gives a null length near 0.37211435, a moving timelike length near 0.36412378 and a null mean expansion near 0.98861934. [Output](trajectory.txt) gives both signs, the first sampled exit refined within a step, and the pressure ratios at $z=8,32,96$. The two finest runs agree to within $10^{-6}$ at these diagnostics. This is a floating-point cross-check with neither interval error bounds nor a guarantee against missed crossings. The existence of an exit and the asymptotic results are analytic.

## Change the action while keeping several tests identical

Put $t=\tanh(kx)$ in the explicit example and replace $\ell$ by $\ell+t^3(1+t)/40$, leaving $p,\nu$ fixed. The correction has the sign of $t$, its derivative with respect to $t$ has magnitude at most $7/40$, and $A-2D-7/40>0$ with the constants of §2. The hypotheses persist. The first two derivatives at the crest and the remote negative slope are unchanged. The new positive slope is $41/20$, so that the selected late pressure ratio is now $481/1200$ rather than $1/3$. The distant pressure condition and normalized observer readings coincide between the two theories. Their entire parent trajectories need not coincide. This explicitly tests why the action must be specified. By contrast, the two competing weak continuations in §8 have the very same action and the very same parent.
