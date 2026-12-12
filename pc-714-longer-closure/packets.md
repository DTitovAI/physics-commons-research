# Randomly oriented regions and long, finite prediction times

Denis Titov (DTitovAI), independent researcher · PC-714 · 12 December 2026 · Developed with OpenAI Codex

## 1. Statement

We use the projected equations of [Theorem 1](window.md) and the angular family and smooth weight $W$ of [Theorem 3](angles.md). Write $p=1-e^{-4\pi/3}>0.98$. All estimates below are uniform in the angle law $\lambda$ and $0<\nu\le1$. The geometry is fixed independently of the future solution.

**Theorem 4.** For any prescribed finite horizon $T$ and all sufficiently large finite $R$ there are smooth initial ensembles on $\mathbb R^3$ with the following properties.

* The ensembles are homogeneous, isotropic, take values strictly inside the three initial bounds of Theorem 1 and have finite dependence range at time zero. They have unique bounded mild evolutions through $T$ and remain mixing under spatial translations.
* All initial joint velocity moments through three agree exactly across the choices of $\lambda$. For fixed spatial lags, the two-point tensors and, for smooth compactly supported frequency tests, the mean spectral energy and instantaneous and cumulative nonlinear input are $p$ times the respective angular predictions up to $O_T((1+\log R)/\sqrt R)$. Constants may depend on the lags and tests. This includes the displayed $C^7$ test $W$. In particular the two endpoint angle laws give a gap **above 0.9999** in net outward transfer divided by the common initial weighted energy at $T=4.8096$ for $0<\nu\le10^{-6}$.
* For any fixed tolerance one can use finitely many values of the fourth-order initial spatial moments to predict the stated observables to that tolerance for all sufficiently large $R$. This is a uniform approximation result with a scale parameter. We do not assert exact identification at finite $R$ for an arbitrary mixing law.

Large regions allow long prediction times. The required size can grow very rapidly with $T$. This is a family of smooth three-dimensional fields with interactions between regions, very far from a general class of developed turbulence.

## 2. Geometry and initialization

Use a unit-intensity Poisson process on rescaled space. Give each center its Voronoi cell intersected with its open ball of radius one, ignoring ties on null boundaries. Dilate everything by $R$ into physical space. Each cell is determined by neighbors at distance at most $2R$ from its center. Erode each cell by $2\sqrt R$, then convolve the indicator with a nonnegative smooth radial unit-mass kernel supported inside radius $\sqrt R$, a rescaling of a fixed kernel. Denote the result by $\chi_i$ at center $i$. It is one farther than $3\sqrt R$ inside, zero within $\sqrt R$ of the exterior, zero outside and has derivatives bounded by $C_j R^{-j/2}$ for $j\ge1$. Supports do not overlap.

At each center put an independent mark with the angular law, frame and phases of Theorem 3, using coordinates relative to that center. The initial field will be the curl of the marked vector potential multiplied by $\chi_i$, summed over centers. Its values in any region are determined within distance $3R$ of that region. The initial dependence range is at most $6R$.

A fixed position is covered by a cell with probability $p$. The probability it is covered but fails to have its entire radius-$l$ neighborhood in the same constant-one core is $O((\sqrt R+l)/R)$. To check this, set $\delta=(3\sqrt R+l)/R$. For small $\delta$, an exceptional point requires a nearest distance within $\delta$ of one or two centers in the ball of radius $1+2\delta$ whose distances to the point differ by at most $2\delta$. Their expected counts are $O(\delta)$ by shell volume, for the pairs by conditioning on the Poisson count in the ball and using independent uniform positions. For larger $\delta$ the bound follows by increasing the constant. The same estimate with the event of being outside and near a cell follows from the unit-radius shell. Isotropy of the law uses the entire random frame and radial kernel.

## 3. A uniform approximate evolution

Take the exact marked flow $b_i(t,x;A)$ from Theorem 3 with amplitude $A$ in place of $a$, $0\le A\le a=1/2$. For every nonzero plane wave of vector $k$ and velocity coefficient $b_k$ use the potential coefficient $i k\times b_k/|k|^2$, in physical coordinates after rotation. Then the curl gives the original field. Denote this potential by $P_i(t,x;A)$, with zero assigned to any vanishing wave vector. The cross product makes it an axial vector under reflections.

All required spatial derivatives, amplitude derivatives and one time derivative of the potential are bounded on $[0,T]$ independently of angle and viscosity. In fact, in the order-$j$ expansion the second velocity has a factor $A^{j+1}\kappa^j$ times a sum bounded by $T^j/j!$, and frequency at most $1+jq$. Differentiating in amplitude has at most polynomial cost in $j$ for each fixed derivative on this bounded interval. Time differentiation follows by the diagonal damping term and the one-step recurrence. Only the side frequency with index $-2$ can approach zero, since $r_n^2=1+2nq\gamma+n^2 q^2$ with $q=1/2$. Its modulus is at least $\kappa$, and it requires at least two interactions, retaining the factor $\kappa^2$ also after amplitude or time differentiation. It therefore causes no singularity. At $A=0$ the potential vanishes.

Use the slowly varying amplitude in the potential **before** taking the total curl,
$$
 v_R(t,x)=\sum_i \operatorname{curl}_x P_i(t,x;a\chi_i(x)).
$$
It is exactly solenoidal. In the constant cores this equals the exact marked flow. At time zero it is the initialization of §2, since the initial potential is linear in amplitude. All initial multiplications and differentiations of a mark are linear operators independent of the unknown angle: the initial inverse Laplacian on the two radii is a fixed polynomial in the Laplacian there. Conditional on the cells the marked fields are independent. Expanding any product through order three, each factor belonging to a given mark is obtained by these fixed operators on its matched moment functions. This proves exact matching. The one-point distribution in the transition layer need not match.

The bounds on initial velocity and gradient differ from the single-mark upper bounds by $O(R^{-1/2})$. For the seminorm the product with $\chi_i$ costs at most $O(R^{-1/4})$ extra by interpolation of its uniform and first-derivative bounds. The remaining terms involve at least one derivative of $\chi_i$ and have uniformly small first derivatives too. Points in different supports are separated by at least $2\sqrt R$, and a point outside a support can be compared using that single smooth extension by zero. Hence the strict slack of the initial bounds persists. Higher fixed derivatives are uniformly bounded as well.

Multiplying a fully evolved wave by a cutoff would give an order-one local nonlinear error. Here, freezing $A$ at any point gives an exact solution with zero pressure gradient. Thus in
$$
 r=\partial_t v_R-\nu\Delta v_R+\operatorname{div}(v_R\otimes v_R)
$$
every remaining term contains at least one derivative of a cutoff. This proves $\|r\|_{C^j_b}\le C_{j,T}/\sqrt R$ at every fixed order. Also $r=\operatorname{div}F$ for a tensor bounded in each such norm independently of $R$: use the skew tensor of the time derivative of the potential for the curl term, $-\nu\nabla v_R$ and $v_R\otimes v_R$ for the rest.

## 4. Pressure and stability without a viscosity cost

Smallness before projection is not by itself sufficient in the uniform norm. With $g_s$ as in Theorem 1 the projected error is
$$
 {\cal R}=r+\int_0^\infty\nabla\operatorname{div}(g_s*r)\,ds
          =r+\nabla p[v_R] .
$$
The equality follows by taking the divergence of $r$, since the linear part is solenoidal. To bound in $C_b^2$, on $0<s<1$ put two derivatives on $r$, on $1<s<R$ use the second heat derivative with integrable spatial norm $O(s^{-1})$, and on $s>R$ use the third heat derivative on $F$ at cost $O(s^{-3/2})$. Additional derivatives through two can go on $r,F$. We get
$$
 \|{\cal R}\|_{C_b^{1,1/2}}\le C_T(1+\log R)/\sqrt R=C_T\epsilon_R .
$$
The same calculation fixes the low-frequency convention. The last norm uses the supremum of the field, its gradient and the half-Hölder seminorm of the gradient.

Let $u$ be the true bounded mild solution from $v_R(0)$, initially defined locally. Write $w=u-v_R$. Along transport by $u$ the source for $w$ in addition to viscosity is
$$
 -w\cdot\nabla v_R-(\nabla p[u]-\nabla p[v_R])-{\cal R}.
$$
The pressure gradient map is locally Lipschitz in $C_b^{1,1/2}$ on solenoidal fields. Indeed, the proof of Theorem 1 gives a quadratic norm bound by splitting the integrals at one, including the trace $-\operatorname{tr}((\nabla u)^2)$ of the Hessian. Polarize and rescale the two arguments to unit norm to get the bilinear bound.

On an interval where $D(t)=\|w(t)\|_{C_b^{1,1/2}}\le1$, the source norm is bounded by $C_T(D+\epsilon_R)$ using also the uniform higher derivatives of $v_R$. In the gradient equation the additional product of first derivatives has $C_b^{0,1/2}$ norm at most $C_T D$. The supremum and gradient bounds follow by the transport maximum principle. For the gradient seminorm use the common Brownian translation argument of Theorem 1, now with a separation factor bounded by $e^{C_T T}$. As $w(0)=0$, this gives
$$
 D(t)\le C'_T\int_0^t(D(s)+\epsilon_R)\,ds .
$$
Gronwall gives $D\le C''_T\epsilon_R$, closing the bootstrap for large $R$. Smooth bounded starts give continuity in this norm by the higher spatial bounds on local intervals. Bounded velocity continues the solution for each positive viscosity. The final estimates and the required choice of $R$ are independent of viscosity. This proves existence through the prescribed horizon, without assuming such existence for arbitrary initial fields. The evolved field is a measurable translation-equivariant function of the marked process by local mild iteration and uniqueness. Mixing follows by approximating events of the marked process by events in bounded regions and using independence for disjoint regions. There is no assertion of finite dependence at positive times.

## 5. Predictions and their errors

At any pair of positions displaced by $z$ and times in $[0,T]$, replacing the true fields and first derivatives by the approximate ones costs $O_T(\epsilon_R)$ in bounded products of fixed degree. For $v_R$ use the constant core when possible and §2 otherwise. The phases in a core have exactly the angular law after translation since the geometry is independent of the marks. The two-point tensor therefore differs from $p$ times the single-mark prediction by at most
$$
 C_T\big(\epsilon_R+|z|/R\big).
$$
This includes the vacuum contribution of zero. The same estimate holds for pairings of velocity with the unprojected nonlinear term $-v\cdot\nabla v$. The pressure and projection do not contribute to the trace of the spectral pairing against a scalar multiplier, by incompressibility.

For compact frequency tests with six continuous derivatives the inverse Fourier kernel has integrable first absolute moment, by integration by parts in the largest coordinate. Integrating the pairing estimates gives the stated error for energy, instantaneous input and its time integral. In particular the initial weighted energy tends to $p/16$, bounded away from zero. The strict Theorem 3 gap $>0.99998$ for the two endpoints yields the claimed uniform $>0.9999$ for large enough finite $R$. This implies a worst-case prediction error above 49.995 percentage points of initial weighted energy with full spatial statistics through order three. We make no total variation comparison of broadened spectra with atomic ones here.

At time zero, form $M_m^{(R)}$ by exactly the differential expression in Theorem 3, including the two polynomial filters, on the full initial field. Outside the transition layers the integrand is either the marked expression or zero. Its absolute value is uniformly bounded for each fixed $m$ by §3. Therefore
$$
 M_m^{(R)}=p(a^4/4)q^{2m}\int\gamma^{2m}d\lambda + O_m(R^{-1/2}).
$$
The moments can be estimated to any additional fixed accuracy by finite differences, uniformly for large $R$, using the higher initial derivative bounds. For each target and tolerance first choose the finite series cutoff and polynomial approximation from Theorem 3. The time, spatial lag and smooth test may enter these choices. All moduli on bounded time intervals can be taken uniform in viscosity, since the truncated heat factors and their frequency derivatives are uniformly bounded there. The integrated polynomial uses a finite linear combination of these inferred moments and the known constant moment. Choose $R$ large enough for the dynamical and moment errors, and then a fine enough finite difference mesh for this **fixed** polynomial. This order of choices is essential because the coefficients after inversion can grow rapidly. In particular, high-order spatial derivatives or very closely spaced measurements may be needed even though only four velocity factors are used.


## 6. A quantitative robustness corollary for three-dimensional perturbations

For the same $T=4.8096$ and $0<\nu\le10^{-6}$ consider the two endpoint ensembles at sufficiently large finite $R$. Norms in this section are mean square per unit volume, $\|X\|^2=\mathbb E|X(0)|^2$ in spatial notation. To each initial field add a solenoidal field $h$ supported in $|k|>2$ in the translation spectral sense with
$$
 \|h\|\le0.01\sqrt p\,a .
$$
Suppose we have a jointly stationary-in-space coupling of the reference $u$ and the perturbed solution $U$, with the mean energy inequality from zero and admissibility of the bounded strong reference as a cross test in the mean weak equation. Then
$$
 \frac{F_W^U(T)}{E_W^U(0)}>0.99\quad(\gamma=0),\qquad
 \frac{F_W^U(T)}{E_W^U(0)}<0.11\quad(\gamma=1).
$$
Here $F$ is defined by the spectral balance formula in Theorem 3. The conclusion applies in particular to bounded smooth solutions with bounded derivatives through this time. For rougher solutions the coupling and weak formulation are explicit hypotheses. The assertion for rough data does not construct a solution map on general random weak solutions.

In more detail, the cross test used is
$$
 \langle U(t),u(t)\rangle-\langle U(0),u(0)\rangle
 =\int_0^t \left(\langle U,\partial_s u\rangle
       -\nu\langle \nabla U,\nabla u\rangle
       +\langle U\otimes U,\nabla u\rangle\right)ds
$$
where the brackets are expectations of contractions. For smooth solutions this follows by translation integration by parts. Pressure gradients are longitudinal with zero mean in the projected convention. Inserting the equation for $u$, using solenoidality to pair $U-u$ with the gradient of $|u|^2/2$, and subtracting the cross identity from the sum of the two energy relations gives
$$
 \|U(t)-u(t)\|^2/2
 \le \|h\|^2/2+\int_0^t \|\operatorname{sym}\nabla u\|_{\infty,\mathrm{op}}\|U-u\|^2 ds.
$$
The strain bound uses an essential supremum over both marks and space. At the crossed endpoint the bound in Theorem 3, §5 holds for every frozen amplitude $A\le a$. The cutoff derivative and the correction in §4 cost $O_T(\epsilon_R)$ extra in the gradient. The strict amplification margin there gives a factor below 6.15 for large $R$. At the parallel endpoint both velocities depend only on $z$ in the local frame. The frozen strain operator norm is bounded by $a\sqrt{1+q^2}/2$ from its single gradient column perpendicular to the velocities. The amplification is below 3.9, including the vanishing correction for large $R$.

The support condition preserves $E_W(0)$ exactly. By §5, take $R$ so large that $E_W(0)\ge0.99 p a^2/4$ and the perturbed initial total energy is at most $2.1 E_W(0)$. The latter uses $\|u(0)\|^2\to p a^2$ and the norm triangle inequality. The weighted final amplitude $\sqrt{E_W(T)/E_W(0)}$ changes by at most $0.01\sqrt{2/0.99}$ times the amplification, hence below $0.088$ and $0.056$, respectively. Take $R$ also large enough for the unperturbed final energy fractions to be below $0.00006$ and above $0.99994$, respectively. This follows from §5, the small return amplitude at the crossed endpoint, and $e^{-2\nu T}$ at the parallel endpoint. The perturbed weighted viscous term is at most $2\nu T(6/5)\,2.1$ in band units. Therefore
$$
 1-(0.008+0.088)^2-2\cdot 10^{-6}T(6/5)\,2.1>0.99,
 \qquad 1-(0.99996-0.056)^2<0.11 .
$$

Taking independent perturbations with a common distribution and finite third moments preserves the exact initial matches through order three. In the resulting pair the separation is above **88 percentage points**. This has nontrivial smooth examples even with no globally preferred shear direction. For instance convolve an independent copy of a bounded mixing isotropic initial vector field from §2 with a smooth radial Fourier multiplier supported in an annulus above two, followed by transverse projection. Choose an annulus of positive spectral mass: the initial covariance has compact spatial support, so its nonzero Fourier density cannot vanish on every such annulus. The kernels and all their spatial derivatives are integrable. Scale the resulting field by a sufficiently small positive constant to preserve the initial slack and the budget. The same bootstrap as in §4, now with a small initial discrepancy, gives existence through $T$ uniformly in viscosity for sufficiently small $C_b^{1,1/2}$ perturbations. No claim is made that this existence argument permits the entire displayed mean-square budget. The perturbed smooth ensembles are mixing, though the annular filter need not preserve finite dependence.

