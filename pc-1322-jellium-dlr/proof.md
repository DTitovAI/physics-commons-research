# Grand canonical local equilibrium in classical three-dimensional jellium at arbitrary positive temperature

Denis Titov · Independent researcher

## 1. Statements

Fix particle density $\rho>0$, inverse temperature $0<\beta<\infty$ and $g(x)=1/|x|$ in $\mathbb R^3$. Write $X$ for a locally finite counting measure. Use a smooth cutoff $\chi$ equal to one near zero, compactly supported, and put $\chi_R(y)=\chi(y/R)$. One may take $\chi$ radial with values in $[0,1]$. For a bounded Borel set $D$ and $x\in D$ define
$$
 U_D(x)=\lim_{R\to\infty}
 \int_{D^c}\chi_R(y)g(x-y)(X(dy)-\rho\,dy)
 -\rho\int_D g(x-y)\,dy.                                      \tag{1}
$$
The last term accounts for the background in the window. No particle of $D$ enters (1).

**Theorem A.** There is a stationary simple point process of intensity $\rho$ and a deterministic activity $a\in(0,\infty)$ such that (1) exists almost surely and, conditional on the entire exterior, the density for the unordered interior particles, summed over all $m\ge0$, is proportional to
$$
 \frac{a^m}{m!}\exp\left\{-\beta\left[
  \sum_{i<j}g(x_i-x_j)+\sum_{i=1}^m U_D(x_i)\right]\right\}
 \prod_{i=1}^m{\bf1}_D(x_i)\,dx_i .                            \tag{2}
$$
This means a conditional law for each fixed bounded Borel window. The potential formula holds simultaneously on bounded sets after isolating finitely many local singularities. The smooth limit is independent of cutoff shape in the class stated, with no dependence on a selected sequence of radii. No convergence of unweighted sharply truncated Coulomb sums is asserted.

**Theorem B.** The process can be taken with
$$
 0<\liminf_{R\to\infty} R^{-2}{\rm Var}\,X(B_R)
 \le\limsup_{R\to\infty} R^{-2}{\rm Var}\,X(B_R)<\infty .
$$
In fact there is a radius-averaged formula and a finite periodic canonical upper bound, proved in [fluctuations.md](fluctuations.md). Here $B_R$ is a radius-$R$ ball. In particular there is no perfect low-frequency gap in the charge spectrum despite the surface-order fluctuations.

**Theorem C.** Every local limit of the fixed-number periodic point laws at density tending to $\rho$ is a mixture of stationary solutions with the above properties. The activity may depend on the component and can be recovered from the exterior. See [canonical.md](canonical.md) for the precise statement and a second proof of existence using adjacent fixed-number laws.

These results address the classical positive-temperature part of [PC-1322](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1322). I use a periodic construction with a soft constraint on total number and then disintegrate one invariant scalar. The result does not assert convergence from every boundary condition. The quantum problems, uniqueness and phase selection are outside the claims. See [source comparison](log.md).

## 2. Canonical estimates on a torus

Let $L$ grow through integers, $V=L^3$, and $G_L$ be the real even zero-mean torus Green function satisfying
$$
 -\Delta G_L=4\pi(\delta_0-V^{-1}).
$$
It scales as $L^{-1}G_1(x/L)$ and is $g$ plus a smooth regular part near zero. These facts follow from the nonzero Fourier coefficients $4\pi/(V|k|^2)$ for $k\in(2\pi/L)\mathbb Z^3$ and local elliptic regularity after subtracting the fundamental solution. In particular $G_L\to g$ locally in $L^1$ and smoothly off the origin. Write
$$
 H_n=\sum_{i<j}G_L(x_i-x_j),\quad
 Z_n=V^{-n}\int e^{-\beta H_n}\,dx^n,\quad
 \phi_X(x)=\sum_{p\in X}G_L(x-p).
$$
Here $Z_0=1$ and $\mathbb E_n$ denotes normalized canonical expectation. A uniform background pairs to zero with the constant-free kernel. The Poisson source of $\phi_X$ is $4\pi(X-n/V)$.

We give estimates uniform for $0\le n\le bV$ for each fixed $b$. Choose a fixed nonnegative smooth radial probability mollifier $\eta$ supported in $B_1$ and periodize it. With $\zeta=\eta*\eta$,
$$
 G_L-G_L*\zeta=q^{\rm per}-V^{-1}\!\int q,\qquad q=g-g*\zeta .
$$
Indeed both sides have the same Laplacian and mean. Newton's shell formula makes $q$ nonnegative and supported in $B_2$. It exceeds $1/(2|x|)$ for $0<|x|<r_0$ with $r_0>0$ fixed. The smoothed kernel has nonnegative Fourier coefficients and bounded value at zero for $L$ large. Consequently
$$
 H_n\ \ge\ \sum_{i<j}q^{\rm per}(x_i-x_j)-C_b n.              \tag{3}
$$
This also proves that the finite partition integrals exist. The uniform particle law gives zero mean energy, so $\mathbb E_n H_n\le0$ by exponential tilting. Thus the expected short-pair cost in (3) is at most $C_b n$. Translation invariance gives uniformly bounded second moments of the number in each fixed bounded window. For a cube of diameter less than $r_0$, bound the ordered pair count by a constant times the cost of short pairs whose first point is in the cube, then cover the window by finitely many such cubes. The same bound on the cost gives an $O_D(\epsilon)$ expected count of pairs closer than $\epsilon<r_0$ in a fixed window.

Crucially the ratios of neighboring normalized integrals are bounded in **both** directions.
$$
 1\le Z_{n+1}/Z_n\le e^{2\beta C_{b+1}} .                    \tag{4}
$$
The first inequality follows by uniform insertion and Jensen, using $\int\phi_X=0$. For the second delete one labeled point under the $(n+1)$-law. Exactly
$$
 Z_n/Z_{n+1}=\mathbb E_{n+1} e^{\beta\phi_{X-\delta_{x_1}}(x_1)}
 \ge \exp(2\beta\,\mathbb E_{n+1} H_{n+1}/(n+1)).
$$
The lower bound (3) applies. In particular, at an ordinary spatial point,
$$
 \mathbb E_n e^{-\beta\phi_X(0)}=Z_{n+1}/Z_n,\qquad
 \mathbb E_n\phi_X(0)=0.                                     \tag{5}
$$
So the negative part has a uniform exponential moment and the absolute first moment is bounded. At a particle, by the same deletion identity, the **positive** part of the voltage omitting that particle has bounded moments of every finite order under uniform choice of a label.

## 3. A soft zero mode and compactness

Use a reference activity $z_0>0$. Take $n$ from $I_L=[\rho V/2,2\rho V]\cap\mathbb Z$ with probabilities proportional to
$$
 w_n=\frac{(z_0 V)^n Z_n}{n!}\exp\{-\beta(n-\rho V)^2/(2L)\}
$$
and then the canonical law. The particular charging term fixes the desired macroscopic density while permitting one-particle changes. It is part of the approximation, not a term of the limiting specification. Define the insertion multiplier
$$
 z_L(n)=z_0\exp\{-\beta(n-\rho V+1/2)/L\}.
$$
For consecutive admissible indices, $w_{n+1}/w_n=z_L(n)V Z_{n+1}/((n+1)Z_n)$. By (4) this is at most $1/2$ above $\rho V+CL$ and at least $2$ below $\rho V-CL$, for $C$ sufficiently large independent of $L$. Comparing with those two threshold weights gives geometric tail bounds. In particular
$$
 n/V\longrightarrow \rho,\qquad
 \mathbb P\{|n-\rho V|>(C+1)L\}\longrightarrow0 .
$$
Both endpoints have vanishing probability. Every limit multiplier is supported in a fixed compact subinterval of $(0,\infty)$, and $z_L(n-1)/z_L(n)=e^{\beta/L}\to1$.

Extend configurations and potentials periodically to Euclidean space. Extract a stationary subsequential limit
$$
  (X_L,\phi_L,z_L,n/V)\Longrightarrow (X,\phi,z,\rho)
$$
in the vague topology for point measures, strong $L^1_{\rm loc}$ for potentials and ordinary topology for the scalars. Here and below $\phi_L=\phi_{X_L}$ on the torus, periodically extended. To see tightness, (3) controls local counts and (5) controls local $L^1$ norms in probability. On nested balls subtract the Newtonian potential of the point sources and constant source restricted to a larger ball. Those potentials are precompact on the smaller ball for bounded source mass, by continuity of translations of $g$ in local $L^1$ and finite nets for the source locations. The residuals are harmonic with bounded local $L^1$ norms and hence precompact farther inside. Exhaust the space with failure probabilities summable and of arbitrarily small total. The pair bound following (3) excludes multiple points in the limit by the open event of two points in an open window at distance below $\epsilon$, counting multiplicity. Local second moments imply uniform integrability of local counts. In particular the intensity is $\rho$. In distributions
$$
 -\Delta\phi=4\pi(X-\rho).
$$
Use the representative smooth away from the points and with singularity $g$ at each point, as supplied by local harmonic decomposition. Its local $L^1$ norm has finite expectation. In fact [the second moment argument](fluctuations.md) applies before taking this limit.

## 4. Insertion before eliminating the potential

On the extended limit space one has, for nonnegative Borel tests $F$,
$$
 \mathbb E\sum_{x\in X} F(x,X-\delta_x,\phi-g(\cdot-x),z)
 =\mathbb E\int F(x,X,\phi,z)\ z e^{-\beta\phi(x)}\,dx .        \tag{6}
$$
Here the potential in the left test is the **reduced** one. This is the Georgii–Nguyen–Zessin insertion identity in an enlarged space. We prove it without assuming convergence of exponential moments.

In the torus formula the left side uses a sum in the central fundamental cell, excludes the lower endpoint of $I_L$, removes the periodic copies of the selected particle, subtracts $G_L(\cdot-x)$ and replaces $z_L(n)$ by $z_L(n-1)$. The right side integrates over the same cell and excludes the upper endpoint. This follows by designating one particle, cancelling the factorial and comparing the two energies and charging factors. On the left the removed background changes the source density to $(n-1)/V$, exactly as in that identity.

Use a bounded continuous test supported in a fixed compact $x$-set and multiply it on both sides by
$$
 h_j(v(x))\,h_j(\log z'),\qquad h_j(t)=\min(1,(j+1-|t|)_+),
$$
where $v,z'$ denote the potential and multiplier **passed to the test**. These are Borel operations, using the limit of shrinking ball averages for evaluation wherever finite and zero cutoff at other points. Use a realization with almost sure convergence of the extracted random elements on their Polish spaces. On the right, local $L^1$ convergence gives convergence in measure of the potentials. The cutoff makes $h_j(t)e^{-\beta t}$ bounded continuous. The other tests converge for each $x$, so the integrals converge in expectation, including deletion of the negligible endpoint.

On the left, match the finitely many points in a larger ball with no point on its boundary, possible almost surely by intensity and simplicity. The reduced potentials converge in local $L^1$ by translation continuity and the local Green function limit. In a small fixed neighborhood of each limiting removed point there are eventually no other points. The reduced potentials have constant Laplacians there converging to $4\pi\rho$. Subtraction of a quadratic and interior harmonic estimates give uniform convergence on a smaller neighborhood, including evaluation at the moving removed point. Thus the tests converge termwise. The local second moment bound handles the sum and the omitted endpoint. This proves equality with the cutoffs. Let $j$ increase to infinity by monotone convergence. Both measures in (6) are locally finite in $x$ by the identity on continuous tests with only an $x$ cutoff. The determining class of continuous tests then gives (6) for all nonnegative Borel tests.

## 5. Reconstructing the voltage from the particles

Let $A$ be the almost sure limit of the ball averages of $\phi$. By the pointwise spatial ergodic theorem for stationary integrable fields, on one full-measure set
$$
 R^{-3}\int f(y/R)\phi(y)\,dy\ \longrightarrow\ A\int f
 \qquad(f\in C_c(\mathbb R^3)).                                \tag{7}
$$
Here $A$ is the conditional mean on the translation-invariant sigma field. In detail apply the multiparameter ergodic theorem to dilates of rational boxes, also for $|\phi|$. One can express the box integrals by differences of orthants cut off at fixed multiples of $R$. Rational rectangular step functions and the bound on large-box averages of $|\phi|$ give the simultaneous assertion and the ball version by approximation. This does not require ergodicity.

Distributional integration by parts gives, for $R$ large and $x$ off the points,
$$
 \int \chi_R(y) g(x-y)(X(dy)-\rho\,dy)
 =\phi(x)+\int \phi(y)K_{R,x}(y)\,dy ,
$$
$$
 K_{R,x}=-(g(x-\cdot)\Delta\chi_R+
             2\nabla_y g(x-y)\cdot\nabla\chi_R)/(4\pi).
$$
One may mollify the fundamental solution near $x$ and then remove the mollification. The annular kernel integrates to $-1$, since the full Laplacian of the compactly supported product integrates to zero and the pole contributes $+1$ after division by $-4\pi$. For $x$ in any fixed compact set,
$$
 R^3 K_{R,x}(R\,\cdot)=K_{1,0}+O(R^{-1})
$$
uniformly on a common compact annulus. Equation (7) proves convergence of the integral term to $-A$, uniformly over that set. This includes nonradial smooth cutoffs. It proves the full compensated potential
$$
 U_X(x)=\phi(x)-A
$$
and gives (1) by deleting the finitely many poles in $D$. After deleting the corresponding local singular functions the same uniform convergence holds through the removed points. For every bounded window $U_D$ is bounded below, by the local decomposition as a smooth function plus finitely many nonnegative exterior poles. Removing or inserting finitely many points changes $U_X$ by exactly the corresponding signed sum of $g$.

The constant cannot simply be dropped when particle numbers vary. Define
$$
 a=z\exp(-\beta A).
$$
On removing one particle as on the left of (6), the spatial mean of the potential does not change, since the ball average of $g(\cdot-x)$ is $O(1/R)$. The scalar $z$ also does not change in (6). Consequently multiplying $F$ by any bounded nonnegative function of the scalar $a$ **computed on its arguments** multiplies both measures in (6) by the same function of the original $a$. Disintegrate over $a$. A countable determining class on bounded $x$-windows yields, for almost every value of $a$ and the corresponding law of $X$,
$$
 \mathbb E_a\sum_{x\in X} f(x,X-\delta_x)
 =\mathbb E_a\int f(x,X)\lambda_X(x)\,dx,\qquad
 \lambda_X(x)=a\exp(-\beta U_X(x)).                            \tag{8}
$$
The representative $U_X$ here is measurable from $X$ via the smooth cutoff, for example along integer radii. Fix a typical such $a$. The conditional extended law is stationary since $a$ is invariant. More explicitly, condition the invariance identities first for a countable dense group of translations and determining tests, then use continuity of translations in the state spaces. The Poisson equation and local integrability imply that the intensity in this conditional law is still $\rho$. To check this, take its expectation against a compact smooth test, using that the expected potential is spatially constant. The needed local integrability and second moments hold simultaneously on a countable exhaustion. In particular one does not select a random density when fixing the effective activity.

## 6. The local law, including particle numbers

Disintegrate (8) by $X|_{D^c}$ with $x$ restricted to $D$. Both sides see the same exterior. For the interior process the intensity for inserting $x$ into $Y$ is
$$
 a\exp\{-\beta(U_D(x)+\sum_{p\in Y}g(x-p))\}.
$$
To make the recursion explicit, let $J_m$ be the conditional expected counting measure of ordered distinct $m$-tuples of interior points on the event of exactly $m$ points. Its mass is $m!$ times that probability. In (8) distinguish the first point and sum over orderings of the remaining $m-1$. The result is $J_m(dx_1,\ldots,dx_m)$ equal to $dx_1\,J_{m-1}(dx_2,\ldots,dx_m)$ times the displayed insertion intensity. Induction gives (2) with common factor $J_0$. Its series converges by the lower bound on $U_D$ and positivity of pair energies. The empty-window probability is positive since otherwise all the probabilities would vanish. Every count has positive conditional probability when $|D|>0$. The recursion applies for any fixed bounded Borel $D$ by measurable restriction and a countable determining class. Local changes preserve the potential prescription, so splitting a larger window gives the same conditional kernel on the smaller one.

Thus the fluctuating-number statement is essential. A conditional law given an additional interior count alone would not prove (2). This completes Theorem A.
