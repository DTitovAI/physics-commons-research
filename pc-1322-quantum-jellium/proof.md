# A canonical quantum ground state of three-dimensional jellium by dilute replication

Denis Titov (Independent researcher)

## 1. Equilibrium condition and result

Take any density $\rho>0$ and any finite positive spin multiplicity, kinetic energy $-\Delta/2$, pair repulsion $g(x)=1/|x|$, and compensating background $\rho\,dx$ in $\mathbb R^3$. The state is gauge invariant on the fermionic CAR algebra over the spinful one-body space and normal on the Fock space of each bounded box. We work at zero temperature. The point process $X$ is the position measurement with spin forgotten. This measurement is used for the interaction only.

A **canonical local change** in an open bounded cube $B$ is a normal trace-preserving quantum operation with bounded Kraus operators in its local Fock algebra, each commuting with the local number. Equivalently in observables the map is $O\mapsto\sum_i K_i^* O K_i$ with $\sum_i K_i^*K_i=1$ strongly and these commutations. It acts on the joint state including correlations outside $B$. This includes arbitrary local number-preserving unitaries, as well as irreversible operations. We allow finitely or countably many Kraus operators. They are even and act trivially on observables supported outside. Any smaller bounded support can be enclosed in such a cube.

Measure kinetic energy in a larger cube containing a collar of $B$ by the **integral of the squared orbital gradients**, with factor $1/2$. Equivalently take the one-body trace against the Neumann kinetic form of that larger cube. We require finite kinetic energy across the interface, so a jump across the boundary can have infinite cost. This is not a prescription for independent boundary conditions inside and outside. Kinetic differences are independent of the larger cube by additivity of the integrals and invariance on the exterior. Use $+\infty$ for a divergent positive local kinetic or short pair cost.

The joint laws of the exterior positions and the count in $B$ coincide before and after. This follows by commuting each Kraus operator through all their bounded joint observables. One may therefore couple the two position laws over this common information. Write $X'$ for the output and $\delta=X'-X$, supported in $\bar B$ with mass zero. This coupling asserts no measurement of a quantum state during the operation.

Here is the exterior prescription. Choose any compactly supported smooth $\chi$ equal to 1 near zero, a reference $x_*\in B$, and form
$$
U_B(x)=\lim_{R\to\infty}\int_{B^c}\chi(y/R)
 \big[g(x-y)-g(x_*-y)\big]\,\big(X(dy)-\rho\,dy\big)
-\rho\int_B[g(x-y)-g(x_*-y)]\,dy . \tag{1}
$$
The interior interaction is $\mathcal P_B(X)=\sum_{\{x,y\}\subset X\cap B}g(x-y)$, over unordered distinct pairs. The condition is
$$
\Delta K+\mathbb E\left[
\mathcal P_B(X')-\mathcal P_B(X)+\int U_B\,d\delta\right]\ge0. \tag{2}
$$
Only an additive constant is immaterial. In particular a uniform electric field would change this test when the dipole changes.

**Theorem.** There exists a stationary locally normal state of intensity $\rho$ satisfying (1)–(2) for all canonical local changes. The far part of (1) converges almost surely and in local uniform mean square, independently of the smooth cutoff. The same convention works for the standard ground-state commutator tests on smooth local number-conserving CAR polynomials, as proved in [tests.md](tests.md). Neither a fixed center of mass nor cancellation of higher multipoles is required.

This addresses one branch of [PC-1322](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1322). It is a direct infinite-volume construction. We do not assert convergence from particular finite boxes, equality with a specified thermodynamic energy, a chemical potential for particle exchange, crystalline order, positive-temperature quantum local Gibbs equations, or results with movable point nuclei. The question of defining equilibrium precedes the phase-transition question in [Lewin, pp. 376–377](https://doi.org/10.5802/crphys.249).

## 2. A stationary energy to minimize

Fix a nonnegative smooth radial probability density $\eta$ of compact support. Put
$$
u=\eta*\eta*g,\quad q=g-u,\quad
\xi=X-\rho\,dx,\quad f=\eta*\xi .
$$
By Newton's theorem $0\le q\le g$ has compact support. The function $u$ is bounded and smooth. In particular $q$ is bounded below by a positive constant at sufficiently small positive distances.

In a stationary state of intensity $\rho$, let $K$ be the mean kinetic energy per unit volume, $Q$ the mean short energy
$$
Q=\tfrac12\mathbb E\sum_{x\in X\cap [0,1)^3}\sum_{y\in X\setminus\{x\}} q(x-y).
$$
Local normality gives simple configurations almost surely, and these local measurements patch by consistency. If $Q$ is finite then counts in each fixed bounded set have finite second moments. Indeed split it into finitely many small cubes on each of which $m(m-1)$ is controlled by the short pairs. The bound is uniform under translations and on bounded-energy families.

Use the translation spectral measure $S_f$ of the real scalar stationary variable $f(0)$, so $\mathbb E[f(0) f(x)]=\int e^{ik\cdot x}\,dS_f(k)$ and the Fourier transform uses $e^{-ik\cdot x}$. All these variables belong to $L^2$ by the count bound. Write
$$
D=\tfrac12\int \frac{4\pi}{|k|^2}\,dS_f(k)
  =2\pi\int_0^\infty \mathbb E\big|(e^{t\Delta/2}f)(0)\big|^2\,dt . \tag{3}
$$
Mass at $k=0$ costs infinity. The second equality follows from the spectral theorem and Tonelli. Convolutions of stationary fields correspond to the usual Fourier multipliers. One can work throughout on the probability space of locally finite measures with its translation action, which is strongly continuous on $L^2$ by approximation with bounded continuous functions.

Minimize $K+Q+D$ at fixed intensity. The usual subtraction of $\rho\,u(0)/2$ for the smeared self term and $\rho^2\int q/2$ for the short background is constant. We will verify the actual Coulomb **difference** directly. No assertion about the numerical value of the minimum is needed.

A translation-invariant filled Fermi ball is a finite trial state. Take the gauge-invariant quasifree state of the momentum projection with the radius giving intensity $\rho$. Its restrictions are normal since the restricted projection is locally trace class (factor through the finite momentum ball). The usual determinant formula gives a pair density at most $\rho^2$ and variance at most $\rho\int |h|^2$ for a real linear statistic with test $h$. The subtracted variance term is the squared Hilbert–Schmidt norm of the compression of $h$ to the occupied space. Apply this to $h=e^{t\Delta/2}\eta$. Its squared norm is bounded at 0 and $O(t^{-3/2})$ at infinity by the heat kernel bound. Thus (3) is finite. Kinetic energy is finite by bounded momentum.

## 3. Attainment

Take a minimizing sequence with bounded $K,Q,D$. On every fixed cube $\Lambda$ the expectation of $d\Gamma(1-\Delta_\Lambda^{\rm Neu})$ is uniformly bounded by the intensity and kinetic energy times the volume. The operator has compact resolvent on local Fock space since each particle costs at least 1 and the one-particle spectrum is discrete with finite multiplicities tending to infinity. Spectral truncation makes the trace of the high block uniformly small. Cauchy–Schwarz on the two factors of a square root of a density matrix makes the off-diagonal trace norm small as well. Diagonal extraction on expanding cubes gives trace-norm convergence of every local restriction, consistency, and a locally normal gauge-invariant state. It is stationary by testing bounded local observables and their translates. The second-moment count bounds give uniform integrability of first moments and prevent intensity loss.

Kinetic energy on a unit cube and the short energy with one point in that cube are positive local observables, hence lower semicontinuous by bounded truncation. For each $t>0$ the linear statistic of $e^{t\Delta/2}\eta$ minus its mean has a law converging weakly to the corresponding limit law. First restrict the test to a large cube and use trace-norm convergence of the local states against bounded continuous functions of this statistic. The omitted tail tends uniformly to zero in $L^2$ by summing the Gaussian suprema on unit cubes times the uniform count norms. The limiting law obeys the same count bounds by truncation. Now truncate the squared statistic from above and use Fatou in $t$ for (3). This proves lower semicontinuity of $D$ and gives a stationary minimizer $\omega$. It also shows that the zero-frequency projection of $f$ vanishes, including in a nonergodic state.

## 4. Single changes versus a stationary competitor

[The field calculation](field.md) proves (1) for this minimizer. In particular with $\nu_R$ a dilated smooth radial probability on an annulus, $g_R=g-g*\nu_R$ is compactly supported, $u_R=\eta*\eta*g_R$, and the truncated long energy is $D_R=\frac12\mathbb E[f(0)(g_R*f)(0)]$. It tends to $D$ on every finite-energy state. The long work $a_R$ in [field.md, Eq. (5)](field.md) of one operation in $B$ has a finite limit $a$. The sum of $a$ and the expected change $\Delta Q_B$ in all short pairs touching $B$ is the interaction work in (2).

Fix any one canonical local change with finite outgoing costs. Choose a cube $C$ of side $L$ containing $B$ strictly inside, with margins larger than the range of $q$ and a positive kinetic collar. Tile by $C_i=C+Li$, $i\in\mathbb Z^3$. Independently with probability $p$ activate a copy of the change at $B_i=B+Li$ in each cell. This is an operation on a single common correlated state. We never replace it by a product of its restrictions.

Indeed, for observables supported in finitely many cells, compose the corresponding commuting unital completely positive maps in the observable picture and then evaluate in $\omega$. Maps from additional cells act as the identity there by evenness and disjoint support. The construction is consistent, positive, locally normal, gauge invariant and lattice stationary after averaging flags. The same argument applies on the CAR algebra by local approximation, using the normal local extensions for the maps. Finally average over a uniform displacement of the lattice in one cell, with the changes translated as well. Translation covariance of $\omega$ gives a fully stationary state $\omega_p$. Measurability follows by translation of local matrix elements in a common larger box (the one-body translation is strongly continuous, and bounded local operators may be approximated strongly by finite-mode operators there).

Each cell count is conserved jointly with all other counts, hence the averaged intensity is unchanged. For the kinetic and short energies of the resulting state,
$$
K(p)-K(0)=p\,\Delta K/L^3,\quad Q(p)-Q(0)=p\,\Delta Q_B/L^3 . \tag{8}
$$
For the first equality integrate on neighborhoods of individual changes and the unchanged complement, using smaller overlapping local boxes for finiteness across seams. More explicitly the state on a collar containing a change is just the one-change mixture, and around the cell boundary it is the original state. Restriction of finite kinetic forms to overlapping boxes gives the same gradient measure on overlaps by the one-particle trace. Local finiteness on any larger cube follows by a smooth quadratic partition of unity and the one-body IMS identity. For the second equality no finite-range pair sees two changes. The cell average of any periodic mean local energy measure is its mass in a cell divided by $L^3$. The costs of all pairs perturbed by one change are counted once.

## 5. Controlling the long-wavelength endpoint

We show $D(p)<\infty$ for all $0\le p\le1$ without summing interactions of dipoles in absolute value.

Before the uniform shift, couple input and output point processes $X,Y$ over their entire identical vector of counts $(m_i)_i$ by conditionally independent sampling given those counts. The vector has the same law because every finite family of count projections is fixed. The configuration spaces are standard Borel. This coupling is lattice stationary by uniqueness of disintegration up to null sets and the countable lattice group. Apply the same uniform displacement to both. The marked configuration with the cell grid is now stationary. It still has $\sup_i\mathbb E m_i^2<\infty$.

A cell's signed difference $\sigma_i=(Y-X)|_{C_i}$ has mass zero. In shifted coordinates let $c_i$ be its center. A compact field with divergence $\eta*\sigma_i$ is
$$
J_i(x)=-\int (z-c_i)\int_0^1\eta(x-c_i-t(z-c_i))\,dt\,\sigma_i(dz).
$$
Differentiate in $t$ to check the sign. Its support is in a fixed enlargement of the cell and $|J_i|\le C_{\eta,L}m_i$. Thus $J=\sum_i J_i$ is stationary of finite mean square by bounded overlap. We have $f_Y-f_X=\operatorname{div}J$. On the common stationary probability space Fourier spectral calculus gives
$$
\int |k|^{-2}\,dS_{f_Y-f_X}(k)\le \mathbb E|J(0)|^2 .
$$
Indeed on frequency annuli this is just the contraction by $ik\cdot/|k|$ on the vector spectral measure. The divergence has zero invariant component, as is also clear by testing its smooth stationary derivative against invariant variables. The field and its derivatives have finite second moments by the same compact-support bound. Exhaust the punctured space by annuli. The triangle inequality in this weighted spectral norm gives the claim using (3) for $X$.

## 6. Extracting the single-change sign

At fixed finite $R$ consider the expectation of the truncated long energy. Before uniform translation its density at a location $x$ is the expectation of
$$
d_R(x)=\tfrac12 f(x)(g_R*f)(x).
$$
This is a quadratic position statistic with finite support around $x$, including the background terms. Truncate local counts first if needed **per cell** when evaluating linear variables. Each product of two such variables, separated into cell contributions, depends on at most two flags. Indeed every map outside the two cells fixes the observable. Within one cell the same flag occurs only once. Expectations are thus polynomials of degree at most two in $p$, even for entangled input. Passing to count limits uses the fixed second moments and bounded kernels at fixed $R$, or interpolation at three probabilities. Hence $D_R(p)$ is quadratic or of lower degree.

Its linear coefficient is exactly $a_R/L^3$. For detail, integrate over $C$ and divide by volume. Differentiating the finite flag expectation at zero adds the differences between changing just cell $i$ and changing none, summed over the finitely many cells affecting the integral. Translate each individual difference back by $Li$. The integrals over $C-Li$ tile all space. Their sum is the total change of the integral of $d_R(x)$ under one change. Only a bounded set contributes. Expanding the smeared square and using symmetry and Fubini gives (5) of [field.md](field.md). This argument includes all pairs within the changed cell in the linear term.

Interpolation between the endpoints therefore yields **exactly**
$$
D_R(p)=(1-p^2)D_R(0)+p^2D_R(1)+p(1-p)a_R/L^3 . \tag{9}
$$
Take $R\to\infty$ at fixed $p$ using Section 5 and the single-change limit. Only now let $p\downarrow0$. Minimality and (8)–(9) give
$$
0\le \lim_{p\downarrow0}\frac{L^3}{p}
\big[K(p)+Q(p)+D(p)-K(0)-Q(0)-D(0)\big]
=\Delta K+\Delta Q_B+a .
$$
This is (2). In particular, no uniform mixing rate of the state and no convergence of a lattice sum of pair dipoles is used. The quantifier over local operations is legitimate since the minimizer was selected once, before choosing any operation.

## 7. Scope and prior work

The earlier [classical submission 1841](https://github.com/OpenRSI-Foundation/physics-commons/issues/1841) addresses positive temperature by a conditional distribution and an absolute potential. Its compensated exterior comparison motivated (1). Here one only needs differences, and there is no use of its classical Gibbs law, its variance estimates or a classical conditional distribution of quantum orbitals. The local kinetic compactness step uses the same restriction principle as in the [earlier continuum-chain argument](https://github.com/DTitovAI/physics-commons-research/tree/025cc0ee0ce788178738e1e6991611965b3aef02/pc-6143-continuum-crystal). The new mechanism in the present argument is (9) together with the finite-energy endpoint coupling in Section 5.

For comparison, [Lewin, Theorem 28](https://arxiv.org/abs/2202.09240) treats classical ground configurations and [Thoma](https://arxiv.org/abs/2303.11486) studies non-rigidity of classical counts. Neither classical input is assumed. The existence proof above concerns canonical quantum stability of a stationary state and leaves the other branches of the public question open.
