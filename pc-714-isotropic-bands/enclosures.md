# Sharp outer intervals on the full space under explicit bounds

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Companion to [Band energy and nonlinear transfer](proof.md). AI-assisted work with OpenAI Codex.

## 1. Aim and class

At a fixed viscosity $\nu>0$ on $[0,1]$ let $u$ be an unforced mild incompressible flow on $\mathbb R^3$, with initial field $a$. The time scale can be changed by rescaling. Write
$$
 |v|_*=\sup_x\|v\|_{L^2(B_1(x))}.
$$
Prescribe a finite bound $B\ge1$ and allow all such fields obeying, for $s,t\in[0,1]$ and $|h|\le1$,
$$
 \begin{split}
 |u(t)|_*&\le B,\qquad |u(t)-u(s)|_*\le B|t-s|^{1/4},\\
 |u(t,\cdot+h)-u(t)|_*&\le B |h|^{1/2},\qquad
 \sqrt t\|u(t)\|_\infty\le B\quad(t>0).
 \end{split}
 \tag{1}
$$
Use the physical velocity, not a coarse-grained evolution. These are extra, quantitative class restrictions. They are not a statistical closure prescription. Consider homogeneous isotropic path laws with those bounds and a given full initial law. We allow all such path laws, without imposing spatial mixing or deterministic selection. Suppose the class is nonempty.

**Enclosure theorem.** For every specified scalar equal-time two-point velocity correlation at any separation, every specified smooth annular band energy and every cumulative nonlinear band input of [the main proof, §2](proof.md), there are finite polynomial optimizations producing rigorous lower and upper bounds. They converge separately to the sharp endpoints for this class. Each level uses only finitely many bounded initial test moments, together with the prescribed parameters. When the target takes one value across the admissible laws, refinement eventually certifies any fixed positive accuracy. When inputs are computable with error bounds, including the smooth filter and bounds on the derivatives used, the procedure can use rational outer approximations. No effective convergence rate or practical cost guarantee is claimed.

For a suitable $B$, the distinct mixing laws of the main theorem both belong to this larger class. Thus the width need not tend to zero, even if each moment of the initial law is supplied in the limit. The positive theorem itself uses no nonuniqueness result. Sections 6–7 prove convergence to one prediction for bounded starts and uniform finite accuracy under a common initial amplitude cap. All the proofs apply equally on a fixed shorter interval by using a rescaled dyadic time grid.

## 2. Why the examples satisfy (1)

Work before the final rescaling. The uniform local initial translation estimate follows from the cutoff homogeneous singularity. Within distance $2|h|$ of a center integrate $C/|y|^2$ and its translate, obtaining $O(|h|)$ for the squared difference. Outside this region the square is bounded by $C|h|^2/|y|^4$ in the core. Its integral is $O(|h|)$. Smooth cutoffs and markers contribute $O(|h|^2)$ at fixed construction parameters. Only a bounded number of sites meet each observation ball. Heat convolution preserves the resulting modulus. For the correction to the heat solution the two bounds in [the localization lemma, §6](localization.md) give the modulus
$$
 C\min(t^{1/4},|h|t^{-1/4})\le C|h|^{1/2}.
$$
The supremum bound follows for the heat part from Gaussian smoothing of $|y|^{-1}$ and for the correction by the scaled Sobolev estimate. For time increments $l>0$, restart the mild equation at $s$ and use the spatial modulus in the heat increment to get $Cl^{1/4}$ (for translations longer than one use the velocity bound). The remaining integral costs at most
$$
 C\int_s^{s+l}(s+l-r)^{-1/2}r^{-1/4}\,dr\le C' l^{1/4},
$$
since $|u(r)^{\otimes2}|_*\lesssim r^{-1/4}$ by the construction. This proves (1) at some finite $B$ uniform across the two laws. We do not compute that particular $B$.

Conversely any mild solution satisfying (1) is smooth for positive time by bounded mild smoothing. Its tensor has local $L^2$ norm bounded by $B^2t^{-1/2}$. The subtracted pressure construction of the localization proof gives the same bound locally for pressure modulo constants. The cubic term is locally integrable up to zero by the supremum and local energy bounds. The pressure times velocity is integrable there by the stated bounds. Taking a compact nonnegative spatial cutoff in the local energy identity from $s>0$ and sending $s\downarrow0$ gives finite local dissipation by monotonicity of its integral and the strong local trace. This passes the full local energy equality. Thus the use of (1) does not introduce paths that evade the local energy balance.

## 3. A compact set described by countably many finite inequalities

Use coordinates $y_{j,Q,t}$ for the vector average over every half-open dyadic cube $Q$ of side $2^{-j}$, $j\ge1$, at every dyadic time $t\in[0,1]$. Impose the following countable constraints, each involving finitely many coordinates.

1. $|Q|\,|y_{j,Q,t}|^2\le B^2$ and each parent average is the mean of its eight children.
2. For each ball of radius one with rational center, sum $|Q|\,|y_{j,Q,t}|^2$ over cubes at a single resolution whose closures are in the ball. Require this to be at most $B^2$. Use the same rule on differences between two dyadic times, with right side $B^2|t-s|^{1/2}$.
3. For each dyadic spatial translation $h$ of length at most one and each resolution at which it is a grid translation, use the same ball sums on $y_{j,Q+h,t}-y_{j,Q,t}$ with right side $B^2|h|$.
4. At positive dyadic times require $t|y_{j,Q,t}|^2\le B^2$.

The first constraints place the coordinates in a compact metrizable product of closed bounded boxes. All the listed constraints are closed polynomial conditions with algebraic coefficients when $B$ is rational. Jensen proves necessity.

For sufficiency, fix a dyadic time. On every bounded union of level-one cubes the step functions form an $L^2$-bounded dyadic martingale by parent consistency and bounds on a finite covering by unit balls (use sufficiently fine levels). Equivalently consecutive increments are orthogonal, so the step functions converge strongly in local $L^2$ to a field with precisely those averages. The inner ball sums give the stated ball bounds in the limit by first using any smaller concentric ball. The same argument works for differences and grid translations. Translation continuity locally and approximation by rational centers and dyadic shifts give the full spatial bounds. The time modulus extends the field uniquely in the complete uniform local $L^2$ norm to all times. Positive-time supremum bounds pass by local convergence. We thus recover exactly the fields satisfying (1) before imposing the equation.

For later use, the reconstruction is uniform on compact sets. On a unit ball let $P_j$ denote the spatial step projection at a dyadic time. For $l=2^{-j}$, Jensen and a change to the difference variable give
$$
 \begin{aligned}
 \int_{B_1}|P_j u-u|^2
 &\le l^{-3}\int_{[-l,l]^3}\int_{B_2}|u(x+h)-u(x)|^2\,dx\,dh\\
 &\le 8 C_{\rm cov}B^2\sqrt3\,l .
 \end{aligned}
$$
Here $B_2$ has the same center as $B_1$, and for example $C_{\rm cov}=125$ suffices by a unit lattice covering of that ball. For a general time replace it by the preceding time at mesh $l$ and add $Bl^{1/4}$ to the norm error. On any fixed compact box the resulting approximant uses finitely many coordinates. In particular all reconstruction errors needed below can be bounded in advance. As a map to continuous time paths in local $L^2$ the reconstruction is continuous: the uniform piecewise approximations are finite-coordinate continuous in the sup-in-time local norm and the limit has continuous paths.

## 4. Countably testing the equation and the laws

Use vector tests $\psi$ given by a unit coordinate vector times a heat kernel of rational positive heat time centered at a rational point. At dyadic $t$ require the three coordinate versions of
$$
 \langle u(t),\psi\rangle-\langle a,e^{\nu t\Delta}\psi\rangle
 -\int_0^t\langle u(r)^{\otimes2},\nabla P e^{\nu(t-r)\Delta}\psi\rangle\,dr=0 .
 \tag{2}
$$
Impose also the scalar Gaussian divergence tests at dyadic times. All terms are meaningful by the local bound and the $O((1+|x|)^{-4})$ tail of the differentiated projected heat kernel at positive smoothed time, uniformly over $0\le r\le t$ for each fixed test. Tests at rational centers suffice by translation continuity. Letting the heat time tend to zero gives the mild equation in distributions by approximate identity. More explicitly, the mild integral is locally convergent in $L^2$ since $|u(r)^{\otimes2}|_*\le B^2 r^{-1/2}$ and the derivative kernel has $L^1$ norm $O_\nu((t-r)^{-1/2})$. Fubini follows with Gaussian tests. Each side of the smoothed identities is continuous in $t$ by (1) and kernel continuity, so testing dyadic times is sufficient.

At the law level impose all expectations of monomials in Gaussian velocity observations at zero equal to the supplied initial values. Require expectations of all finite products of these observations at dyadic times to agree with those on the field transformed by each member of a countable dense set of Euclidean motions. One may use rational translations, rotations from normalized nonzero rational quaternions and a reflection. These constraints give the initial law and full spatial invariance: the bounded observations separate paths by Gaussian regularization, finite-dimensional moments on compact boxes determine their distributions, and spatial motions are continuous on the path space with local topology. Equivalently the polynomial algebra of these observations is dense in the continuous functions on the compact path model by Stone–Weierstrass. No moments of singular point values at the initial time are required.

For a two-point correlation at separation $h$, take as path functional
$$
 \int_{[0,1]^3} u_i(t,x)u_j(t,x+h)\,dx .
$$
Its expectation is the desired correlation by homogeneity. This convention avoids dependence on point representatives. The band energies can likewise use averages over a unit cube, and the cumulative inputs may use the balance (1) of [the main proof](proof.md). All are uniformly bounded continuous functionals of the coordinate arrays satisfying §3, as are the residuals (2) and law observations.

## 5. Finite problems and convergence

Here are explicit approximation and optimization rules. In each functional first truncate spatial integrals to a large box. Uniform unit-ball bounds and summation over unit cubes bound the omitted tail for a kernel bounded by $C(1+|x|)^{-4}$ by $C'/(1+L)$ outside radius $L\ge1$ about its center. For example one can sum over rings of unit cubes in the maximum norm, with $(2n+1)^3-(2n-1)^3$ cubes at radius $n$ on a centered lattice. Each cube fits inside a unit ball, so the $L^1$ masses of velocity and its tensor are bounded by $B$ and $B^2$. Adjust by a fixed enlargement for a bounded set of output locations. Gaussians and fixed smooth rapidly decreasing filters have at least this decay. Products of filtered observations use the resulting bounds on each factor.

On the truncated region replace the velocity by the step approximation of §3. For a unit ball the local $L^1$ error of a quadratic product is bounded by $(2B+e)e$ for $L^2$ error $e$, also with the second factor on a translated ball. For unrestricted tests on the finite region sum the unit-ball estimates. Integrating the step expressions leaves finite polynomials in coordinates. Coefficients can be approximated outwards by quadrature of known kernels. For (2) the Gaussian heat time is bounded below by the test heat time. The Newtonian contribution can be evaluated by integrating third heat derivatives from that positive time to infinity with integrable bounds on the tail and derivatives, as in [localization, §3](localization.md). Smooth compactly supported Fourier filters with supplied derivative bounds give computable rapidly decreasing kernel bounds by integration by parts. Use bounded coordinate boxes when rounding polynomial coefficients. These steps give for each functional $F$ a rational polynomial $p_{F,j}$ with uniform error $\le2^{-j}$ on the **infinite consistent** arrays of §3, for computable test parameters. Computable data equalities can likewise be rounded outwards with vanishing error.

Enumerate all exact coordinate constraints, the smoothed equation and divergence residuals, and the law tests. At stage $m$:

* Use the first $m$ exact coordinate constraints. Include every coordinate needed below with its individual box bound, even when its parent constraints have not yet been listed.
* For each of the first $m$ path residuals $F$ require $|p_{F,j}|\le2^{-j}$ on the individual arrays, for **all** $1\le j\le m$. At the law level do the same for expectations of the first $m$ moment and invariance residuals with any additional data rounding error included.
* For the target $G$, introduce one common scalar $z$ and require $|z-\mathbb E p_{G,j}|\le2^{-j}$ for every $1\le j\le m$. Minimize and maximize $z$ over probability laws of feasible arrays.

Each finite problem has compact support variables. The expected vector of its finite list of polynomial features lies in the convex hull of the image of the compact feasible array set. In dimension $d$, at most $d+1$ points suffice by Carathéodory, so the problem reduces to finite real polynomial optimization in arrays and weights. For instance one can use quantifier elimination with rational outward bounds. Every actual law is feasible with the correct target. Finite box and moment bounds also bound the scalar variable $z$ by using its first accuracy constraint. The bounds are nested for a fixed retained list of approximants.

To prove sharpness, extend finite arrays by zero in unused coordinates in the common compact product. Pass to a weakly convergent subsequence of extremizing measures and a limit of the bounded $z$ values. All fixed pathwise inequalities eventually hold on the supports and are closed. All fixed polynomial expectation constraints pass by continuity. Thus the limit is supported on the exact consistent field space of §3. Only **now** use the uniform polynomial errors there and let $j$ tend to infinity for each test. This gives the exact equation, the initial law, spatial invariance and $z=\mathbb E G$. This argument is why all earlier accuracies are retained: a spurious finite array need not have any path reconstruction. Since no true law was excluded, the two limits are the actual extrema. For linear expectations all intermediate values are attainable by mixing the laws within this larger class.

This is a set of possible predictions conditional on (1) and the initial information. The sharp endpoints need not correspond to spatially mixing or deterministically selected laws. One must not infer a unique physical forecast from endpoint convergence alone.

## 6. When the bounds converge to one prediction

Here is a positive consequence for the **same** model, without a profile assumption. If the supplied initial law is concentrated on essentially bounded fields, the two endpoints in §1 coincide. The individual essential bounds need not agree across samples. This is conditional on nonemptiness of the path class with (1). It does not supply such an a priori bound for arbitrary smooth Navier–Stokes data.

To prove this, fix one initial field $a$ with $\|a\|_\infty=A<\infty$ and a path $u$ in the class. The derivative heat kernel estimate gives a local bounded mild solution $v$ on $[0,t_0]$ by contraction in the uniform norm, since the bilinear cost is $C_\nu\sqrt{t_0}$ and the heat part is bounded by $A$. Both solutions are smooth at positive times. They approach one another in $|\cdot|_*$ at zero: use (1) for $u$, and for $v$ use the spatial modulus of $a$ in the heat term and a uniform $O(\sqrt t)$ nonlinear correction. We give the local comparison directly; compare also the infinite-energy uniqueness theory of [Bradshaw and Tsai](https://arxiv.org/abs/1907.00256).

Write $w=u-v$, $q=p_u-p_v$, $Y(t)=|w(t)|_*^2$. For each ball of radius two, by the subtracted-kernel pressure formula in [localization, §6](localization.md), after subtraction of a spatial constant at each time,
$$
 \|q(t)\|_{L^2(B_2)}\le C(\|u(t)\|_\infty+\|v(t)\|_\infty)\sqrt{Y(t)}.
$$
Use the near $L^2$ multiplier bound on $u\otimes w+w\otimes v$ and sum the far derivative tail against its uniformly local $L^1$ bound. For a smooth cutoff $0\le\zeta\le1$ equal to one on the concentric unit ball and supported in $B_2$, test the difference equation by $\zeta w$ from time $\epsilon>0$. The advection terms are $u\cdot\nabla w+w\cdot\nabla v$. The first costs $C\|u\|_\infty Y$ by incompressibility. Integrate the second by parts using $\operatorname{div}w=0$; the interior term costs at most
$$
 \tfrac{\nu}{2}\int\zeta|\nabla w|^2+C_\nu\|v\|_\infty^2 Y,
$$
and the cutoff term at most $C\|v\|_\infty Y$. The pressure term uses the preceding estimate against $w\cdot\nabla\zeta$ (the constant cancels), and the remaining diffusion cutoff term costs $C\nu Y$. All constants are uniform in the ball center. Send $\epsilon\downarrow0$, discard the remaining nonnegative dissipation and take the supremum over centers. This gives
$$
 Y(t)\le C_\nu\int_0^t(1+\|u(r)\|_\infty+\|v(r)\|_\infty+\|v(r)\|_\infty^2)Y(r)\,dr .
$$
The coefficient is integrable by (1) and boundedness of $v$. Thus $Y=0$ by Gronwall. Starting at any common positive time, bounded mild uniqueness on a compact positive-time interval follows by the same short-time contraction. Two admissible paths from $a$ must therefore agree on the entire interval. Disintegrate each law on the compact metrizable path model over the initial field. The conditional laws are point masses on the same singleton fibers almost surely, proving the assertion.

## 7. A uniform finite-information certificate with one extra bound

If a common bound $\|a\|_\infty\le A$ is specified, the procedure also gives a **uniform** finite accuracy guarantee over this smaller class. Fix the target, $\nu,B,A$ and tolerance $\varepsilon>0$. Add the coordinate inequalities $|y_{j,Q,0}|^2\le A^2$ at zero, equivalent in the limit to the essential bound by the step reconstruction. Run two copies of §5 with the same path and symmetry constraints and without prescribed initial data. Instead, require the two laws to agree on the first $m$ initial test moments within the sum of their polynomial errors at each retained accuracy. Maximize $z_1-z_2$. This is again a finite polynomial optimization using two finite atomic laws, with zero fields feasible.

The maxima tend to zero. Otherwise the compactness argument in §5 gives two admissible limiting laws with the same full initial law, supported initially on fields bounded by $A$, and separated target values, contradicting §6. Consequently refinement until the certified upper bound falls below $\varepsilon$ terminates for computable parameters with the stated quantitative information. To allow finite precision of the supplied moments one may also permit an extra $2^{-j}$ disagreement at accuracy $j$ in each pair constraint. The limit proof is unchanged. Use initial data intervals of diameter at most that extra allowance for the resulting one-law prediction. Any two feasible forecasts then differ by less than $\varepsilon$. This gives a stopping test independent of the particular unknown initial distribution. Coefficients such as $A^2,B^2$ can use nested outward rational intervals with all previous precisions retained.

Together with [the smooth construction](smooth.md) this gives a distinction between pointwise and uniform prediction. With (1) alone every bounded smooth start in this class has a unique continuation. For any fixed input law of such starts the single-law intervals shrink. Under the profile hypothesis the required moment order is unbounded across those laws for some fixed $B$ and target accuracy, even with spatial mixing. Adding a common initial amplitude cap gives a uniform finite order for each prescribed accuracy. No polynomial cost or Reynolds-uniform bound follows.

## 8. Scope of spectral prediction

The argument applies to any finite collection of the indicated tests by taking the maximum of the required levels. Varying smooth compact radial weights probes the spectrum as a measure away from zero. The full equal-time covariance determines the whole finite spectral measure. At frequencies where the radial measure has no atom, ball or interval energies can also be bracketed by smooth inner and outer weights with vanishing limiting difference for a unique law. For an interval strictly away from zero, take the weights to be squares of smooth band filters, bounded by one and converging from the two sides except at the endpoints. This follows by dominated convergence. For cumulative input, apply the same reasoning to the endpoint energies and the time-integrated dissipation measure on a bounded annulus when the relevant boundaries are null for all three measures. These are integrated or weak predictions, without a claim of pointwise accuracy for the density at every wavenumber.
