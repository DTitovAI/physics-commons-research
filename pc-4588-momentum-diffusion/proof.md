# A collapsing distance for Hamiltonian driving with momentum diffusion

## Statement and interpretation

We answer [PC-4588](https://openrsi.foundation/openrsi-physics/commons/p/PC-004588/) in the full phase-space potential model of [Movilla Miangolarra, Sabbagh and Kolchinsky, (43)–(48), note 80](https://arxiv.org/abs/2606.00698). Fix $T>0$, $z=(x,v)\in\mathbb R^{2d}$, $d\ge1$. Let $\mathcal S$ be the smooth positive probability densities with finite second moment and a Poincaré inequality. Use the weak length convention: curves continuous in $W_2$ in this state class, the equation in distributions, measurable potentials with weak gradients, and integrated quadratic cost. In the constructions even the full gradient is square integrable against $dt\,\rho_t$. The Poincaré constant can depend on the density. No common bound on derivatives of the Hamiltonian or restriction to potential forces depending on position alone is imposed.

Write $P\mu$ for the position marginal and $\Pi$ for couplings. For every $\epsilon>0$ the **intrinsic** distance satisfies
$$
 d_\epsilon^2(\mu,\nu)=
 \min_{\pi\in\Pi(\mu,\nu)}
 \int\frac{|x-y|^2+\epsilon |v-w|^2}{T^2+\epsilon}\,
            d\pi((x,v),(y,w)).                                   \tag{1}
$$
It follows that the limit of the distances is $W_2(P\mu,P\nu)/T$. It separates precisely the pairs with different position marginals, and is a metric on the quotient by equality of those marginals.

On continuous phase-space paths in the uniform $W_2$ topology the limiting variational action is
$$
            \mathcal A_*(\rho)=T^{-2}\int_0^\tau |(P\rho)'|_{W_2}^2\,dt,
                                                                    \tag{2}
$$
finite precisely for an absolutely continuous position law with square integrable metric speed. We prove Gamma convergence, including fixed endpoints in $\mathcal S$, and also identify the metric action of the limiting pseudodistance. The limiting action need not equal the cost of following a prescribed path exactly. For the **unregularized** momentum-only equation the endpoint infimum of entropy production equals $W_2^2(P\mu,P\nu)/(T^2\tau)$, with exact endpoints. A minimizing potential need not exist. We give an example below.

## 1. Lower bounds and the control matrix

With the bracket in (44), the equation is $\partial_t\rho+\operatorname{div}(\rho b)=0$ with
$$
 b=M_\epsilon\nabla\phi,\qquad
 M_\epsilon=\begin{pmatrix}-\epsilon I&T I\\-T I&-I\end{pmatrix},\qquad
 Q_\epsilon=M_\epsilon^{-t}D_\epsilon M_\epsilon^{-1}
       =\frac1{T^2+\epsilon}\begin{pmatrix}I&0\\0&\epsilon I\end{pmatrix}.
                                                                    \tag{3}
$$
The skew part contracted against the Hessian vanishes. The cost is exactly $\int b^t Q_\epsilon b\,d\rho\,dt$, including at $\epsilon=0$ since $M_0$ is invertible. For positive $\epsilon$ the potential at a tangent is unique modulo constants by testing a difference against itself. The weak formulation on the mean-zero weighted Sobolev space is coercive up to the overall sign by Poincaré. In particular the potentials constructed below realize the specified tangent costs. For $T>0$ they correspond to $H=T(\phi-\log\rho)$ and the stated quadratic cost is the entropy production in the model.

For $\epsilon>0$ apply the continuity-equation speed estimate after the linear map $Q_\epsilon^{1/2}$, using [Ambrosio and Gigli, Theorem 2.29(B)](https://www.math.umd.edu/~yanir/OT/AmbrosioGigliDec2011.pdf). This gives the lower bound in (1) for length, or the right side of (1) divided by $\tau$ for energy. At zero, project to $x$, conditioning the horizontal velocity on $x$, and apply Jensen and the same estimate. The projection is justified by compact cutoffs for integrable velocity. In particular it holds for full square-integrable gradients. It also holds whenever the marginal continuity equation is part of the weak formulation. The lower bound is now (2). The coupling minimum at zero equals $W_2^2(P\mu,P\nu)/T^2$ by lifting a position coupling with the conditional velocity laws.

The projection lower bound at zero has a direct antecedent in [Muratore-Ginanneschi, §5, (45)–(48)](https://arxiv.org/abs/1401.3394), with different units. Here the sharpness argument will hold at fixed parameters, without taking a kinetic scale-separation limit.

The reverse bound has to address the gradient restriction. A displacement interpolation of a general optimal plan need not itself give an allowed velocity.

## 2. An approximate transport lemma at fixed $\epsilon\ge0$

Write $M=M_\epsilon$, $Q=Q_\epsilon$ and $|a|_Q^2=a^tQa$. Use the $L^2(\rho)$ speed in this seminorm for length $\ell_Q$, and ordinary velocity for length $\ell_2$. Fix $\mu,\nu\in\mathcal S$ and any coupling $\pi$ of them. Set $C_F(\pi)=(\int|z-z'|_F^2\,d\pi)^{1/2}$ for $F=Q,I$. Given $\eta>0$ one can go from $\mu$ to within $\eta$ of $\nu$ in $W_2$ with
$$
             \ell_Q\le C_Q(\pi)+\eta,\qquad
             \ell_2\le C_I(\pi)+\eta.                              \tag{4}
$$
All curves in this lemma are finite compositions of smooth flows with compact spatial support. The image of a smooth positive density remains smooth and positive. Lipschitz pushforward preserves the Poincaré inequality by the chain rule. The maps here are bi-Lipschitz at each finite time.

**Preparing finitely many balls.** Quantize the target in $L^2$ by finitely many points $y_j$ and leave a tail of the source stationary outside a large cube. The quantization error and the integral of $|z|^2+\max_j |y_j|^2$ on the source tail can be made arbitrarily small, in that order. Split the cube into fine cells. In each cell assign masses to the targets according to the quantized coupling, ignoring the variation of the source within a cell. This can be implemented to arbitrary accuracy by finitely many disjoint closed balls of arbitrarily small radii lying inside cells, one target per ball. Indeed, in each bounded open cell cover at least half the remaining volume by finitely many sufficiently small grid cubes inside the open remainder and put a closed ball of one third the side length at each center. Each round removes a fixed fraction of remaining volume. Stop after finitely many rounds using absolute continuity of the mass. The maximal mass of one ball can be made arbitrarily small. Order the balls in a cell and cut the cumulative mass list at the required partial sums, with error bounded by the missing mass plus one largest ball per cut. The cell boundaries have zero mass.

Perturb the targets individually by arbitrarily little so the simultaneous straight segments $c_i(t)$, from the distinct centers $c_i$ to their assigned perturbed targets on $0\le t\le1$, never meet at equal time. For each pair the final difference must avoid a ray, a null set since $2d\ge2$. There is then positive minimum simultaneous separation. All speeds are bounded by a fixed $B$ depending only on the chosen cube and target list (allow a unit perturbation). With ball masses as weights, the root-mean-square speeds in both norms are at most the respective $C_F(\pi)$ of (4) plus arbitrarily small error. Here and below this follows by the triangle inequality in $L^2$ for the quantization and cell errors. Reassigning mass $\delta$ inside these bounded sets costs at most a constant times $\sqrt\delta$ in either norm.

**Compressing.** The symmetric part of $M$ is $-D_\epsilon$. Also $\|e^{sM}\|\le C e^{-\lambda s}$ for some $\lambda>0$, since the two-by-two matrix has negative trace and positive determinant, including at zero. In each ball use a radial potential with gradient
$$
             \chi_i(|z-c_i|)(z-c_i).
$$
Here $0\le\chi_i\le1$ equals one on a slightly smaller concentric core and vanishes near the boundary. Choose its primitive zero outside and sum over balls. Radii are nonincreasing. Core trajectories relative to their centers are $e^{sM}(z-c_i)$, so their ordinary $L^2$ length costs at most $C_M$ times the largest ball radius, uniformly over all final times. Choose a finite compression time $S$ making all core radii less than a prescribed small $h$, with $4h$ below the minimum separation. This choice can use the original radii. Only then choose the discarded shells thin enough. Their additional ordinary length is bounded by $S\|M\|$ times the largest radius times the square root of the total shell mass. The $Q$ lengths are bounded by ordinary lengths times $\|Q^{1/2}\|$. Uncovered points stay fixed during compression.

**Translation.** Near $c_i(t)$ use the potential
$$
        \chi(|z-c_i(t)|/h)\, (M^{-1}\dot c_i(t))\cdot(z-c_i(t))
$$
where a fixed smooth cutoff equals one up to one and zero from two onwards. Sum over $i$. The supports are disjoint. The cores translate exactly, and the gradient everywhere is bounded by $C\|M^{-1}\|B$, independently of the separation, since the linear factor cancels the inverse cutoff length. Every leftover particle moves by at most $C_M B$, and its collective length contribution is at most this bound times the square root of leftover mass. Thus choose the large cube so the tail error including $B^2$ times tail mass is small (finite second moment), and choose uncovered and shell masses sufficiently small inside it. All core endpoints are within $h$ plus the perturbation of the quantized target. Matching each target mass up to the discarded and rounding errors and using the same tail estimates proves the endpoint approximation in $W_2$. Taking the cells, radii, errors and $h$ sufficiently small gives (4). A very small simultaneous separation only increases the finite compression time, which was allowed for before choosing the shell thickness.

## 3. Exact endpoints, including at zero regularization

Apply (4) once for the given coupling with endpoint error below $\delta$. From the new state use an ordinary optimal $W_2$ coupling to the target and repeat with errors below $\delta/2,\delta/4,\ldots$. The accumulated additional ordinary length is $O(\delta)$, and additional $Q$ length at most $\|Q^{1/2}\|$ times that. Every intermediate density is in $\mathcal S$. The ordinary length of the tail tends to zero, so the path extends continuously to the exact prescribed endpoint, itself in $\mathcal S$. Consequently (4) holds with exact endpoint too, allowing arbitrarily small slack.

To prescribe duration $\tau$, use arclength for the sum of the two instantaneous speeds $s_Q+\xi s_2$ with $\xi>0$, deleting stationary times and rescaling to $[0,\tau]$. In this clock the sum is at most $(\ell_Q+\xi\ell_2)/\tau$ almost everywhere. Equivalently one may add a strictly positive integrable clock density of arbitrarily small total mass before changing time. The potential scales linearly by the time derivative of the old clock with respect to the new. Hence the full velocity and gradient are square integrable, while the action is at most $(\ell_Q+\xi\ell_2+o(1))^2/\tau$. The continuity equation extends to the accumulation time by integrability and endpoint continuity. Sending slack and $\xi$ to zero proves (1) and the entropy infimum at zero. This construction uses weak time derivatives, with smooth spatial densities at **every** time. There is no extra singular state at a joining time.

**Finite joins at positive regularization.** Even the countable tail can be avoided at fixed $\epsilon>0$. Two states at ordinary $W_2$ distance $r$ can be joined with $Q$ length at most $\|D_\epsilon^{-1/2}\|(r+o(1))$. Here is a direct bridge. Approximate an optimal coupling by one with density bounded above and below by positive constants relative to the product of its marginals. Use finite partitions of small mean-square quantization error on both sides, preserve the joint cell masses and resample inside each cell by the conditional marginal, then mix in a small fraction of the product. This preserves both marginals and gives the claimed approximation by the triangle inequality. For such a pair $(X,Y)$ take the laws of
$$
 (1-t)X+tY+\delta t(1-t)G,\qquad 0\le t\le1
$$
with an independent full standard Gaussian. They are smooth positive inside, with the correct endpoints. The joint input satisfies Poincaré by tensorization (iterate conditional variance) and bounded density comparison. Lipschitz pushforward applies. The conditional mean of the displayed particle velocity gives a continuity-equation velocity $w$ of integrated $L^2$ length at most $r+o(1)$ as the approximations improve and $\delta\to0$. Solve the coercive tangent equation at each time and test against its potential. This gives $\|D_\epsilon^{1/2}\nabla\phi\|_{L^2(\rho)}\le\|D_\epsilon^{-1/2}w\|_{L^2(\rho)}$. Solutions can be chosen measurably by finite-dimensional Galerkin approximation on a fixed countable span of smooth compact tests dense modulo constants (cut off and mollify), using coercivity for convergence at each time. The bridge thus suffices for the final error in (4) at fixed positive regularization.

For the limit in (1), every coupling gives the position lower bound with factor $1/(T^2+\epsilon)$. Any fixed lift of an optimal position coupling has finite velocity cost by the endpoint second moments and gives the matching upper limit.

## 4. Finite action and relaxation on path space

Give the integrated action value infinity off the admissible paths. Work on $C([0,\tau];\mathcal P_2(\mathbb R^{2d}))$ with the uniform $W_2$ topology. At zero take the infimum over weak potentials on the given path, requiring full gradients square integrable in space-time. Then (2) is both the Gamma limit of the positive regularizations and the lower semicontinuous relaxation of the zero action. The same conclusions hold with the two endpoints fixed in $\mathcal S$.

For a time partition $(t_i)$, the liminf is at least
$$
       \frac1{T^2}\sum_i
       \frac{W_2(P\rho_{t_i},P\rho_{t_{i+1}})^2}{t_{i+1}-t_i}.
$$
Use (3) on each interval and continuity of the marginal map. The supremum is (2), also the partition definition of metric energy. For clarity, a finite supremum implies absolute continuity by Cauchy–Schwarz over disjoint intervals. For such paths the partition sums are bounded by the integral of speed squared. Conversely the step functions of distance divided by interval length on successively finer uniform partitions converge almost everywhere to the metric speed: take real distances to a countable dense set of points on the path. Their ordinary derivatives are bounded by the speed, and the supremum of their absolute derivatives is an upper gradient by integrating and taking the supremum. This gives the speed almost everywhere, so the step functions have liminf at least the speed and limsup at most the speed by differentiation of the integrated upper gradient. Apply Fatou.

For recovery it matters that position-optimal couplings can move momenta far, even for nearby phase-space laws. We give details to preserve the full path topology.

* On each interval of a finite partition take a lift of an optimal position coupling of its endpoint states. First move only $x$ along the straight lines of this coupling, keeping $v$ fixed. Use a fraction $1-\delta$ of the interval. The resulting intermediate law $\zeta$ has the final position marginal. The first piece stays within $W_2(\mu,\nu)$ of the initial law $\mu$, where $\nu$ is the final law on the interval.
* On the remaining time interpolate by **mixtures** from $\zeta$ to $\nu$. Every mixture has the final position marginal and is within $W_2(\zeta,\nu)\le 2W_2(\mu,\nu)$ of $\nu$ by coupling the stationary part identically. Subdivide this mixture into $k$ equal time pieces, using a same-position coupling of $\zeta,\nu$ on just the changing fraction $1/k$. This gives full root-mean-square displacement tending to zero per piece as $k$ grows. Its position displacement is zero.
* These prescriptions are a finite list of knot laws and couplings. Approximate each knot law arbitrarily well in $W_2$ by a finite mixture of equal-width nondegenerate Gaussians (quantize and smooth), retaining prescribed endpoints. Such mixtures satisfy Poincaré. Indeed control the within-component variances by the Gaussian inequality. The difference of two component means of a test function is the integral of its expected directional derivative along the interpolated centers. Each intermediate Gaussian density is bounded by a finite multiple of the sum of the endpoint densities by the Gaussian formula and weighted arithmetic-geometric mean. This controls the between-component variance too. Glue the old couplings to the approximations by conditional laws. The change of each root-mean-square displacement, full or horizontal, is bounded by the sum of its two knot errors.
* On every piece use §3 for that coupling. The ordinary length is at most its full root-mean-square displacement plus arbitrarily small slack, regardless of the constants in the construction. This keeps the paths uniformly close as the original mesh tends to zero and $k$ tends to infinity. At any **fixed** finite subdivision and choice of knot approximations the upper action bounds tend, as $\epsilon\downarrow0$, to the horizontal sums divided by $T^2$, up to arbitrarily small slack. The construction also works directly at zero. Knot errors can be made arbitrarily small relative to the finitely many interval lengths. Before these errors the horizontal bound is at most $\mathcal A_*(\rho)/(1-\delta)$ by the first two steps.

Taking meshes and $\delta$ to zero, with $k$ sufficiently large, then errors sufficiently small and a diagonal choice of regularization thresholds proves recovery. In particular there is no assumption of bounded vertical speeds uniformly over the recovering sequence.

## 5. Prescribed paths and failure of attainment

A fixed smooth solution of the zero equation with full gradient square integrable has its own entropy action $\int|\nabla_v\phi|^2\,d\rho\,dt$. Any two such controls on that path have equal vertical gradients, by testing the homogeneous difference against itself. For this same path the regularized costs converge to that entropy action. Indeed subtract the two weak equations, test with $\phi_\epsilon-\phi$, and use Cauchy–Schwarz to get
$$
 \|D_\epsilon^{1/2}\nabla(\phi_\epsilon-\phi)\|_{L^2(\rho)}
             \le \sqrt\epsilon\|\nabla_x\phi\|_{L^2(\rho)} .
$$
This statement concerns following a feasible path exactly. The variational limit (2) permits nearby paths.

For an example start with a standard product Gaussian and take $\phi=(|x|^2+|v|^2)/2$ at zero regularization. The law is transported by $e^{tM_0}$. Its entropy action over a short time $s$ is $ds+O(s^2)$. The position covariance has zero first derivative at zero by (3). The position law is an isotropic Gaussian with standard deviation $1+O(t^2)$ and derivative $O(t)$, so (2) is $O(s^3)$ by coupling with a common standard Gaussian. This distinguishes the two path actions.

Finally take endpoints with the same Gaussian position marginal and independent centered Gaussian momenta of different variances. Zero action would force $\nabla_v\phi=0$. The only remaining motion is a translation of momentum at each fixed $x$ by the time integral of $-T\nabla_x\phi$. Indeed disintegrate the weak equation over the fixed marginal and solve the translation equation, for example by the conditional characteristic functions. These translations cannot change the conditional variance. The zero infimum given above is therefore not attained.

**Temperature convention.** The physical formula uses $T>0$. If one puts $T=0$ purely in the metric equations, (1) for $\epsilon>0$ still follows by the same proof. The costs then have weights $1/\epsilon,1$. They increase to infinity for unequal position marginals and otherwise to the least mean squared momentum displacement among same-position couplings. This follows by tightness of couplings and lower semicontinuity, testing the reverse bound by a same-position coupling. The finite-action limit in that convention is the partition energy for this extended distance. The liminf follows on each partition, and recovery uses just a same-position optimal coupling on every interval, approximating knot errors by $o(\sqrt\epsilon)$ for each fixed partition, then §3 for positive $\epsilon$ and diagonalization. The full displacement on a short interval tends to zero for finite partition energy. No inverse-temperature interpretation at $T=0$ is needed.
