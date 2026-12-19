# Adaptive observation curves for remote Euler jets

Denis Titov · [PC-90403](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90403) · partial result

Use $E=\{1/2\le|x|\le3/4\}$, $L_n=1+\lceil\log_2 n\rceil$ and
$$ Z_n(x)=\frac{\partial_t^n X(0,x)}{n!\,L_n^n},\qquad R_n(x)=|Z_n(x)|^{1/n}.$$
The real continuous initial curl has integral zero, support in the central quarter disk, and norm at most one in the sup plus inverse-log modulus norm of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3443).

## Theorem

Fix any integer $Q\ge2$. Almost surely in the family of Section 1 there is **one** such curl (the sampled curl) and there are constants $N,b,H>0$ with the following property. For every real $A>1$, every integer $M\ge N$, and **every** nonzero real polynomial $p(x_1,x_2)$ of degree at most $e^M$ with $q\le Q$ nonzero monomials, at most $q-1$ orders in $[M,AM]$ have even one label $x\in E$ with
$$\operatorname{dist}(x,\{p=0\})\le e^{-(H+2b)AM},\qquad R_n(x)\le e^{-HA}. \tag{1}$$
Distance is to the real zero set in the plane, with infinity for the empty set. One may use any prescribed smaller positive support radius. The field may depend on $Q$, but the constants and field are independent of the subsequent choice of coefficients, monomials, block, and observing labels.

Thus for $Q\ge6$ with $M\ge2$, in each sufficiently late dyadic block every line has at most two bad orders, every circle at most three in the four-function basis $1,x_1,x_2,x_1^2+x_2^2$, and every conic at most five. These assertions hold simultaneously, including for a curve fitted after inspecting the field and the whole block. The offending label can move freely along the curve at every missed order. In the circle assertion include this four-function basis before sampling. A fixed $q$-function linearly independent polynomial basis also works with $q-1$ misses, as detailed below. For a fixed polynomial curve the order count through $T\ge N$ is at most $(q-1)(1+\log(T/N)/\log A)$ once its degree is at most $e^N$, by successive blocks. Here one can use the exact curve or the order-dependent smaller radius $e^{-(H+2b)An}$.

This extends the near-coincident two-label comparison in [issue 3673](https://github.com/OpenRSI-Foundation/physics-commons/issues/3673) to incidence relations among widely separated labels. Merely applying a fixed-set almost-sure estimate to each curve does not give a single realization for all curves. [Issue 3668](https://github.com/OpenRSI-Foundation/physics-commons/issues/3668) separately proposes a deterministic existence solution. Our theorem is a probability-one property of a specified family of random fields with a tunable number of simultaneous orders. It does not show eventual absence of bad orders on the entire annulus.

## 1. Input estimates and a family with a larger triangular margin

We use the two-probe construction of [Zhang and Cui](https://github.com/DelicateNorman/euler-remote-annulus/blob/d74eff27aff178587a6ac6ffbe006be406a120b2/submission/proof.md) and the uniform earlier-order version of its estimates in [Yu, Sections 1–3, equations (4), (8), (13), (14)](https://github.com/hmyuuu/OP/blob/36449aca070658208e04a01f8b65714cb4f772b0/problems/PC-090403-remote-euler-jet-zeros/proof.md). We specify the inputs and explain the parameter changes. No multi-order probabilistic estimate is assumed.

Take $K=5000+1000Q$, $D=2K+2000$, and choose a power of two $\Lambda\ge 2^{24}$ larger than $100(K+1000)$. At stage $k\ge0$ use
$$ N_k=\Lambda^k,\qquad J=\tau N_k,\qquad P=N_{k+1},$$
with $\tau\ge\Lambda$ a sufficiently large even integer. Orders $N_k\le n<P$ are assigned to this stage only. Use the background shells, directions $h_0,h_n[\xi]$ and smooth profiles of the cited construction. Specifically the shells have angular factor $\cos(2\theta)$, radial profiles $\phi(e^j r)/(1+\log2+j)$ for $J/2\le j\le J$, with fixed smooth nonnegative nonzero $\phi$ supported in $(1,2)$. Add at sufficiently late stages
$$\alpha_J h_0+\epsilon_J\sum_{N_k\le n<P}h_n[\xi_n],\qquad
 \alpha_J=e^{-KJ},\qquad\epsilon_J=e^{-DJ}.$$
Here $h_0$ and the two-coordinate $h_n$ are exactly the [extrapolated probes](https://github.com/DelicateNorman/euler-remote-annulus/blob/d74eff27aff178587a6ac6ffbe006be406a120b2/modes.md) with radii $e^{-20J},e^{-60J},e^{-120J}$ and intrinsic factors $e^{-400J},e^{-200J}$, using extrapolation degree $P$. All coordinates of $\xi_n$ are independent uniform on $[-1,1]$. Write $g$ for the sum and $f=g/B$ for a common fixed norm bound $B\ge1$.

Here are the precise input properties. Put $\widehat Z_m=P_m(g)/L_m^m$ with $P_m$ the time Taylor coefficient. Use $F$ for all background shells through the current stage and all probes at earlier stages.

* The sum converges uniformly, is continuous and mean zero with a common modulus bound. Indeed the supports are separated by scale, each main shell obeys the modulus by the sup and gradient bounds, and the summed probe $C^1$ bound at one stage is $e^{-10J}$ or less. Increasing $\tau$ shrinks all supports. The gradient of $F$ is $O(e^J)$ and its support stays outside $|x|<e^{-J}$, since $120J/\Lambda<J$. These are the background hypotheses of the local input estimates.
* For $m\le P$ the normalized jet, its label Lipschitz bound on a padded annulus and its data derivatives of fixed order up to two in unit norm directions cost at most $e^J$. This also holds for the first-derivative difference with an extra factor of the $L^8$ data difference and for polynomial coefficients in a bounded number of unit directions. This is the $C^m$ bound and fixed-parameter interpolation in the cited papers. Choose $\tau$ large after $\Lambda$ so $C^P\le e^J$, increasing $C$ for each fixed cost.
* For any $1\le m\le P$ and $N_k\le n<P$, the first derivative at $F$ applied to $h_n$ is at most $e^{-10JP}$ after normalization by $L_m^m$. The mixed derivative applied to $(h_0,h_n)$ equals $e^{-600J}T_{m,n}/L_m^m$ within that same error. This is Yu (14), including earlier orders. The real matrix $T_{m,n}$ is zero for $m<n$. At $m=n$ its normalized least singular value is at least $e^{-J}$ uniformly over $E$ after the choice of $\tau$. Indeed the direct strain accumulates a fixed same-phase contribution per stage and the wall part is bounded. The earlier probes have no mode two. Here $L_n\le 1+(k+1)\log_2\Lambda$ so the fixed exponential base in the diagonal bound in (13) can depend on $\Lambda$ but is positive. Absorb its cost by increasing $\tau$. The local extrapolation (14) uses $P\le J$, the fixed background estimates above and no upper bound on $\Lambda$. The leading diagonal is fixed as the controls of this stage and all earlier stages vary, by the absence of the second angular mode in the probes and the formula for $T_{n,n}$.

For clarity, the changed amplitude estimates follow here. Let $A_{mn}$ denote the derivative of $\widehat Z_m$ in direction $h_n$ at the full $g$, before multiplication by $\epsilon_J$. Uniformly on the entire control cube,
$$
 \|A_{mn}-e^{-(K+600)J}T_{m,n}/L_m^m\|\le e^{-(2K-10)J},
 \qquad \|A_{mn}\|\le e^{-(K-10)J}\qquad (1\le m\le P). \tag{2}
$$
Indeed the future stages have $L^8$ norm $O(e^{-\Lambda J/8})$ by area and boundedness. Removing them and then the variable probes of this stage costs at most $C e^J(e^{-\Lambda J/8}+\epsilon_J)$. The remaining derivative is a polynomial in $\alpha_J$. Terms of degree at least two cost at most $2e^J\alpha_J^2$ by the coefficient bound. The constant and linear terms are the preceding input, the linear coefficient itself bounded by $e^J$. Since $P\to\infty$ and $\Lambda>100(K+1000)$ the displayed margins follow. This is why increasing the order budget $Q$ is compatible with a single construction.

## 2. Distinct labels and any fixed number of orders

Fix $1\le q\le Q$, late $n_1<\cdots<n_q=m$, and **arbitrary different or repeated** $x_i\in E$. Freeze all other coordinates. Average the Jacobian of $(\widehat Z_{n_i}(x_i))_i$ in the $q$ selected controls along any segment of the cube. Write $J_i$ for the stage scale of $n_i$. Multiply row $i$ by $e^{-\lambda_i J_i}$ and column $j$ by $e^{(D+K+602+\lambda_j)J_j}$, with $\lambda_i=4+620(i-1)$. This scaling applies to two-coordinate blocks.

The resulting diagonal blocks have least singular value at least one by (2) and the fixed leading matrix on each segment. The off-diagonal block norms tend to zero uniformly as the first order tends to infinity:

* For $i<j$ triangular cancellation and (2) give at most $\exp[-(K-612-\lambda_j)J_j-\lambda_i J_i]$.
* For $i>j$ in the same stage, (2) gives at most $\exp[(612+\lambda_j-\lambda_i)J_i]$.
* For $J_i>J_j$ the crude derivative bound in the later row gives at most $\exp[(1-\lambda_i)J_i+(K+602+\lambda_j)J_j]$ since the unscaled entry is bounded by $e^{J_i-DJ_j}$. Here $J_j\le J_i/\Lambda$.

All exponents have strict negative margins. Since $Q$ is fixed the scaled matrix has least singular value at least $1/2$. Undoing the scaling, using $J_i\le\tau m$ and $Z_{n_i}=B^{-n_i}\widehat Z_{n_i}$, proves a lower Lipschitz bound $e^{-bm}$ for the map of the selected controls to the selected values, for some fixed $b\ge1$. Indeed the averaged Jacobian applied to the difference of the two inputs is the difference of the outputs. Enlarge $b$ to bound the label Lipschitz constants by $e^{bm}$. Conditional diameter in the $2q$-dimensional control cube and integration now give
$$\Pr\{\max_i |Z_{n_i}(x_i)|\le r\}\le C_Q e^{2qbm}r^{2q}\qquad(r>0). \tag{3}$$
The same matrix argument works for the unchanged parameters of Yu (15) up to $Q=8$, since $4+620\cdot7=4344<5000-612$. The amplitude change above removes this fixed ceiling.

## 3. A coefficient-free net bound

In a fixed box in $\mathbb R^d$ the zero set of a nonzero real polynomial of degree at most $L\ge1$ meets at most $C_d(1+L)^d\delta^{-(d-1)}$ cubes of a regular grid of side $\delta\le1$. Here is an elementary proof. Enlarge the box slightly to cover all relevant full cubes. For $d=1$ count roots. In dimension $d\ge2$, count first cubes with zeros on a face. For each coordinate direction, at most $L$ parallel grid hyperplanes give identically zero restrictions, by divisibility. The remaining $O(1/\delta)$ hyperplanes are treated by induction in dimension. Counting a shared face twice costs only a constant. This gives a bound $C_d(1+L)^{d-1}\delta^{-(d-1)}$ for this step.

In a remaining cube containing a zero, the boundary is connected and has constant strict sign. An interior extremum therefore has zero gradient. Charge this cube to the zero set of a single fixed nonzero first partial derivative of the polynomial. Its degree has decreased by at least one. Repeat the face step and sum over the at most $L$ decreases, stopping at a nonzero constant. This gives the claimed bound, including singular polynomials. The same count up to a dimensional factor covers the $\delta$-neighborhood by adding neighboring cubes.

## 4. Incidence and summation

For an ordered set of $q$ distinct monomials $p_1,\ldots,p_q$ of degree at most $e^m$, consider
$$\mathcal D(y_1,\ldots,y_q)=\det[p_j(y_i)]_{i,j=1}^q.$$
This polynomial in $2q$ variables has degree at most $q e^m$ and is not identically zero. Otherwise all evaluation vectors span a proper subspace, contradicting independence. Any $q$ points on the zero set of one nonzero combination satisfy $\mathcal D=0$, even if the curve or the evaluation matrix is singular.

Take $H=(8Q+10)(b+1)$ and $\delta=e^{-(H+2b)m}$. For each support, tuples in $E^q$ within coordinatewise distance $\delta$ of some such tuple on $\mathcal D=0$ admit a net of size at most $C_Q e^{2qm}\delta^{-(2q-1)}$ by Section 3. Take representatives in $E^q$, increasing radii by a fixed factor. Points off $E$ in the determinant test are harmless because they lie in a fixed enlarged box. There are at most $C_Q e^{2qm}$ supports. If all $q$ values have norm at most $e^{-Hm}$, the nearest net point has all values bounded by $2e^{-Hm}$ for large $m$. Using (3), and at most $m^q$ order choices ending at $m$, the failure probability is bounded by
$$C_Q m^q\exp\{[4q+(6q-2)b-H]m\}.$$
This is summable. All tests use finite deterministic nets. Borel–Cantelli over $m$ and the finite list of $q$ gives one realization and a common starting order. In a block of (1), any $q$ failures would have largest order $m\le AM$, degree at most $e^m$, distances at most $\delta$, and $|Z_{n_i}|\le e^{-HA n_i}\le e^{-Hm}$. This contradicts the preceding exclusion. No union over real $A$ is required.

Exactly the same proof applies to a prescribed list of independent polynomial bases, at most $e^{2qm}$ bases of size $q$ and degree at most $e^m$ at level $m$, chosen before sampling. Include the displayed circle basis in addition to all monomial supports. For any given block the bound $q-1$ is natural: if that many orders have exact zeros anywhere, one can always fit a nonzero combination of $q$ basis functions through one zero from each. The theorem gives the complementary upper bound even for thickened curves and exponentially small nonzero values.
