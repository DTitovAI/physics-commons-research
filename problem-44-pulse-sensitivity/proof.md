# A pulse-area versus amplitude-sensitivity inequality for a global blockade CZ gate

## Statement

Consider the ideal, resonant model of [OpenPhysics-Bench, Problem 44](https://openrsi.foundation/openrsi-physics/#task-rydberg-robust-cz). There is one measurable common complex control $\Omega$, perfect blockade, no decay, and no detuning. Use units with $|\Omega|\le1$. Write $\mathcal A=\int|\Omega|\,dt$. The target phases are fixed at the nominal pulse. Let $\eta$ bound the **norm** of each nominal state error, with the target convention below. Write $D$ for the largest norm of a final state derivative with respect to **one** of the two independent fractional amplitude errors, over the computational inputs, at zero error.

**Theorem 1.** Each row is a separate implication. If the area and nominal error are at most the first two entries, then $D$ strictly exceeds the third. One can replace $D$ throughout by the possibly smaller quantity

$$
D_c=\max\{\|\partial_\epsilon\psi_{10}(\epsilon,\epsilon)|_0\|,
\tfrac12\|\partial_\epsilon\psi_{11}(\epsilon,\epsilon)|_0\|\}.
$$

Here the derivatives follow a *common* fractional perturbation. The factor one half is part of the definition.

| Maximum area | Maximum state norm error | Strict lower bound on sensitivity |
|---:|---:|---:|
|12|$10^{-5}$|0.5|
|13|$10^{-5}$|0.25|
|13.5|$10^{-5}$|0.13|
|13.5|0.001|0.1|
|13.5|0.005|0.075|
|13.5|0.01|0.02|
|14|0.001|0.01|
|14.2|$10^{-5}$|0.001|
|14.28|$10^{-5}$|0.0001|
|14.315|$10^{-5}$|$10^{-8}$|

The thresholds are certified one-sided bounds. There is no assertion of sharpness or of interpolation between rows. They imply step bounds by monotonicity. The nominal infidelity test can only further restrict the feasible set. All claims concern amplitude sensitivities, with no conversion into a lower bound on the error at any fixed nonzero noise level.

**Corollary.** Under the acceptance tolerances, every admissible pulse has $T\ge\mathcal A>14.315$. The accompanying [explicit pulse](submission/pulse.json) passes all tests at

$$
T=\frac{699158506795909}{48828125000000}=14.31876621918021632.
$$

Thus the best attainable *milestone* is L2. Both the 13.50 target and the 14.28 waypoint are impossible. The discrete submission set is finite. For a continuum of bounded controls the infimum is at least 14.315 and at most the displayed rational duration. No exact optimum or uniqueness is claimed. The printed reference is the numerical time near 14.32 in [Jandura, Thompson & Pupillo, PRX Quantum 4, 020336 (2023), section III.A](https://doi.org/10.1103/PRXQuantum.4.020336). The short-pulse question and the comparison with the printed precision are benchmark questions. We make no priority claim for the L2 ceiling.

## 1. The two blocks share one entire response

For a real amplitude multiplier $x$, let $U_x$ be the propagator for the Hamiltonian $x H(t)$ with $H_{12}=\Omega(t)/2$, $H_{21}=\overline{\Omega(t)}/2$ and zero diagonal. Start in the first basis vector $e$. It describes a single driven atom. In the double block the normalized bright direction has coordinates proportional to $(1+\epsilon_1,1+\epsilon_2)$ in the one-excitation space. The orthogonal state decouples. The multiplier is the Euclidean length of this pair. In particular a common perturbation changes the multiplier from $\sqrt2$ to $\sqrt2(1+\epsilon)$ without moving the bright direction. The triangle inequality gives $D_c\le D$.

Fix a row, set $s$ equal to half the first entry and suppose $\mathcal A\le 2s$, $D_c\le D_0$ where $D_0$ is the last entry. Define $\psi(y)=U_{y/s}e$, $f(y)=\langle e,\psi(y)\rangle$. Then

* $f$ is entire, even, $f(0)=1$, and $|f(u+iv)|\le e^{|v|}$.
* For real $y$, $\|\psi(y)\|=1$ and $\|\psi^{(d)}(y)\|\le1$ for $d=1,2,3$.

Indeed the time-ordered expansion converges on compact sets. Diagonal conjugation by $\mathrm{diag}(1,-1)$ reverses $x$. Around real $u$ the interaction picture uses a unitarily rotated generator of integrated norm $\mathcal A/(2s)\le1$. Its coefficient of order $d$ in the offset has norm at most $1/d!$ by integration over the ordered simplex. This gives both bounds.

At $y_1=s,y_2=\sqrt2s$ the targets are $z_1e,z_2e$, where $z_1=f(s)/|f(s)|=e^{i\theta}$ and $z_2=-e^{2i\theta}$. For the errors here the return amplitude cannot vanish. Conjugation of the real-axis data, extended as $\overline{f(\bar y)}$, allows $0\le\theta\le\pi$. We have $\|\psi'(y_j)\|\le d_j$ with $d_1=D_0/s$ and $d_2=\sqrt2D_0/s$. The factor for the second block comes from the common perturbation and the half in $D_c$.

Use the six observations in each block, in this order, with $g_j(y)=\overline z_j f(y)$ holding $z_j$ fixed,

$$
(\Re g_j,\Re g'_j,\Re g''_j,\Re g'''_j,\Im g_j,\Im g'_j)(y_j).
$$

Their componentwise errors from $(1,0,0,0,0,0)$ are bounded by

$$
e_j=(\eta^2/2,\ \eta d_j,\ \eta+d_j^2,\ \eta+3d_j,\ (j-1)\eta,\ d_j).\tag{1}
$$

For the first entry use the squared distance between two unit vectors. For derivatives, the first three derivatives of $\|\psi\|^2=1$ give $\Re\langle\psi,\psi^{(r)}\rangle$ equal to $0,-\|\psi'\|^2,-3\Re\langle\psi',\psi''\rangle$ respectively. Replacing $\psi$ in that first slot by the target costs at most $\eta d_j$ in order one and $\eta$ in orders two and three. The first imaginary value vanishes by the choice of phase. The last row of Theorem 1 uses slightly enlarged errors in both implementations. No exact vanishing of a tolerated error is assumed.

## 2. An exact sampling identity

For the even function above, let $a_k=f(k\pi)$. Then $a_0=1$, $|a_k|\le1$ and

$$
f(y)=\frac{\sin y}{y}+\sum_{k\ge1} a_k\,(-1)^k \frac{2y\sin y}{y^2-\pi^2k^2}.\tag{2}
$$

Integrate $f(w)/((w^2-y^2)\sin w)$ around the square with real and imaginary coordinates bounded by $(M+\tfrac12)\pi$. On its boundary $|f(w)/\sin w|$ is bounded independently of $M$ by the exponential bound. Hence the integral tends to zero as $O(1/M)$. The two residues at $\pm y$ sum to $f(y)/(y\sin y)$, and the others are at $k\pi$. This proves (2) away from removable points. Paired terms are locally $O(k^{-2})$, so compact convergence and analytic differentiation justify the derivative columns as well.

Use the first $n=88$ positive samples explicitly. In each remaining paired term expand the denominator geometrically. For $p=2j+1$, $0\le j<J=18$, add one column

$$
M_{j,d}(y)=\frac{2\,\partial_y^d(y^p\sin y)}{\pi^{p+1}\,p\,n^p}.
$$

The shared unknown multiplying this column is $p n^p\sum_{k>n}(-1)^{k+1}a_k k^{-p-1}$, of modulus at most one by integral comparison. All nodes obey $0<y<44\pi$. Let $\widehat M$ be obtained by Leibniz expansion, bounding each sine derivative by one in absolute value. The ratio of consecutive corresponding terms for $j\ge J$ is at most

$$
(y/(\pi n))^2(1+2/(2J+1-d))^d < 1/2 .
$$

The falling factorial contributes at most $d$ factors of the displayed type. Thus the remaining error for any evaluation or derivative is bounded by $r_d(y)=2\widehat M_{J,d}(y)$. This is an infinite-series bound even for controls with an arbitrary number of phase changes.

## 3. A finite contradiction for a continuum of phases

The files [dual.json](dual.json) and [frontier.json](frontier.json) contain rational weights. In the first file there is one phase mesh for area 14.315. In the second there are nine tuples $(2s,D_0,\eta,\text{mesh})$. A mesh node `x` = $[p,b]$ means $\theta=\pi p/2^b$. The twelve integers `l` divided by $10^{12}$ give real weights $w_{j,0},\ldots,w_{j,5}$ for the two blocks of (1). Each row $[p,q,x,y]$ of `g` gives an extra function value at $Y=\pi p/q$ with complex weight $\xi=(x+iy)/10^{12}$.

For $0\le d\le3$ put $v_{jd}=w_{j,d}-i w_{j,4+d}$ for $d<2$ and $v_{jd}=w_{j,d}$ otherwise. Take the real part of

$$
\sum_{j,d}v_{jd}\bar z_j f^{(d)}(y_j)+\sum_Y \xi_Y f(Y).
$$

Its lower bound is $w_{1,0}+w_{2,0}-\sum |w_{j,l}|e_{j,l}-\sum|\xi_Y|$. Inserting the columns of Section 2, denote the complex coefficients of the independent disk variables by
$c_k=e^{-i\theta}A_k-e^{-2i\theta}B_k+E_k$. Here $A,B$ come from the two blocks before their phase factors, and $E$ from the extras. The constant column is $k=0$. Therefore feasibility requires

$$
m = w_{1,0}+w_{2,0}-\sum |w|e-\sum|\xi_Y|(1+r_0(Y))
-\sum |v_{jd}|r_d(y_j)-\Re c_0-\sum_{k>0}|c_k|\le0.\tag{3}
$$

Off-grid values can be used freely in this test because the unit bound on the real axis is global. Dropping dependence among the disk variables only weakens the contradiction.

Between consecutive mesh nodes interpolate all the weights affinely in the phase, inserting zero weights wherever a node has no corresponding extra. All terms on the right of (3) except the phase-dependent column terms are concave or affine. On a phase interval of length $h$, the error of linear interpolation of $c_k$ is bounded by

$$
P_k=\frac{h^2}{8}\big(\max |A_k|+4\max |B_k|\big)
+\frac h4\big(|\Delta A_k|+2|\Delta B_k|\big).\tag{4}
$$

Indeed the second derivative of a linear function times $e^{-ij\theta}$ has norm at most $j^2\max|A|+2j|\Delta A|/h$. Integrating the linear-interpolation Green kernel gives the factor $h^2/8$ for complex values as well. Convexity of the modulus and linearity of the real part now give $m\ge\min(m_L,m_R)-\sum P_k$. The replay checks strict positivity on every interval, including the constant column penalty, and exact coverage from $0$ to $\pi$. For the last row this requires 107 intervals, with every padded margin above $0.00007046$. The other nine rows also have positive margins. This contradicts (3) and proves Theorem 1.

The search used progressively refined linear programs on sampled disks, adding supporting half-planes at points of large violation. The optimality of any such program and the precision of its floating-point output play no role in (3).

### Independent tail calculation

[audit.py](audit.py) evaluates 512 paired kernels directly by differentiating their rational denominators. For the rest take only the leading $2y\sin y/(\pi^2 k^2)$ with alternating sign, using $\sum_{k>K}k^{-2}\le1/K$. On the complex circle of radius one about $y$, $|\sin w|\le\cosh 1<2$. The geometric remainder after the leading term and the Cauchy estimate for its derivative give the alternative bound

$$
r_d(y)\le\frac{4d!(y+1)^3}{3\pi^4 K^3[1-((y+1)/(\pi K))^2]} .
$$

Here $r_d$ denotes the error for this alternative representation. All ten meshes again pass. The two calculations share the response identity and the dual witnesses. This is an internal computational cross-check.

## 4. Explicit upper witness

The pulse has 2048 equal time slices with freely varying complex phases. We first solved for a phase odd under time reflection. Releasing this symmetry and optimizing both sine and cosine coefficients improved the duration. Integer export uses a small inward rounding of the controls. Only the exported rational numbers are tested.

For a segment $(d,x,y)$ at scale $q$ with $r=\sqrt{x^2+y^2}>0$, write $h=dr/(2q^2)$ and $v=(-y-ix)/r$. Its propagator at multiplier $k$ has first column $(\cos kh,v\sin kh)$, second column $(-\bar v\sin kh,\cos kh)$. A zero field gives the identity. [upper.py](upper.py) propagates the column and its exact multiplier derivative. At $k=\sqrt2$ denote these by $(g,h_b)$ and $(i_b,j_b)$. For each separate error, the derivative squared norm in the physical three-state block is

$$
(|i_b|^2+|j_b|^2)/2+|h_b|^2/4 .
$$

The last term is the rotation of the bright vector, orthogonal to the bright state with derivative norm $1/2$. The single-atom derivative needs no conversion. The checker also tests state errors including leakage and the two-qubit infidelity with the fixed nominal phases.

The independent closed-form replay bounds squared state errors by $1.88\,10^{-29}$, derivative norms by $1.51\,10^{-13}$ and infidelity by $3.89\,10^{-30}$. The local official interval checker passed the exported file at both resolutions (L2). Its verification concerns the upper witness alone.

## Scope

These inequalities concern a single shared drive with the stated error model. If the two blocks can be controlled independently the shared response step needs a new argument. Extra levels or nonideal blockade can also change the multiplier model. No exact best pulse, experimental performance or universal bound for those models is asserted. See [reproduction instructions](README.md).
