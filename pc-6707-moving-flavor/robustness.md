# Perturbing the angular and spatial symmetries

The fixed-density proof and [response estimate](response.md) give a stability corollary. It is useful because the exact pulse in (4) is symmetric enough that its **factorized** trajectory reduces to two polar rings.

Fix a finite nonexceptional age $T>0$ as in Section 4 of the response estimate, a compact time interval with $T$ in the interior, and an initial observation point at the origin. Start with the eight directions in the main proof. One may replace each by $r$ distinct nearby directions of equal weight $1/(8r)$ and the same sign, with $r$ arbitrary and finite. Use the same cubic comb for each direction and $\epsilon=a^3/(8r)$. One may also perturb the initial unit spin vectors continuously in initial position, periodically with period $2\pi$ in each coordinate, e.g. by rotations that depend on all three coordinates. Use the same product initial data in both evolutions. There is a sufficiently small positive uniform perturbation size, depending on $T$ and the interval, for which the following hold.

1. The diagonal reference background has a fast unstable linear mode, and the signed crossing at preparation persists.
2. At fixed $a$ the volume-limit errors of tagged occupations and squared coherence remain nontrivial analytic functions. Both have nonzero norm on any peak window of positive length.
3. For fixed perturbed data, after the volume limit and for small enough $a$, the difference of the two nearby peak heights for each tagged direction is still of order $\epsilon$. Here the reference peak is the one of the actual factorized solution with the same perturbed data. The two models are compared at the same microscopic spacing. These assertions concern finite-time continuation of the pulse, without assuming exact two-ring reduction for the perturbed data.

## Proof

At the pure diagonal background take a transverse wave with spatial factor $e^{-ix_3(t)}$. With direction index $i$ put $A_{ij}=(1-v_i\cdot v_j)/(8r)$ and $s_i=\pm1$. Equation (2) linearizes on this wave to
$$
 \dot w_i=i[(v_{i,3}+\sum_j A_{ij}s_j)w_i-s_i c\sum_j A_{ij}w_j].
$$
The alias-free convolution still holds for the translated combs. At coincident copies the subspace constant within each original direction carries the original eight-dimensional matrix. The complementary zero-sum modes within each direction have imaginary eigenvalues $i s_i(v-v^2)$. On the eight-dimensional part the subspace constant on each ring has eigenvalues $\pm\gamma$ from (3). Thus $+\gamma$ is an isolated spectral value in the open right half-plane. Take a small circle in that half-plane enclosing it and no other distinct value. The resolvent bound there is uniform in $r$ in maximum norm by the projection onto within-direction means, of norm one, and its complement of norm at most two. Perturbing the velocities by at most $\delta$ changes the matrix in maximum row-sum norm by $O(\delta)$ uniformly in $r$. The Neumann series on the circle and continuity of the finite-dimensional spectral projection preserve an eigenvalue inside. The signs at preparation persist by $u(0)>0$ and smallness. This is a linear test about the diagonal reference gas. The pulse statement itself follows by finite-time estimates.

At coincident copies, (2) and the continuum version of (9) have exactly the same values per copied direction as in the original problem, by uniqueness and the normalized angular sums. For streaming over bounded times, changes of the incident kernels and their first two time derivatives in absolute row sum are $O_{H_0}(\delta)$ by bounded displacements, the angular factor and summable kernel derivatives. The same holds for the supremum of the source kernel $J_{ij}/\epsilon$. The bounds are uniform in the multiplicities. Gronwall for (2) controls the change in the factorized solution and the equations themselves then control its first two time derivatives. Gronwall for (9) in the continuum controls the change in both responses, provided the initial perturbation and velocity changes are small. In particular, the nonzero scalar leading coefficients at the unperturbed peaks stay bounded away from zero at the nearby perturbed extrema. Use the strict curvature and continuity of the original response on a small neighborhood of $T$.

For the volume limit at fixed spacing, periodic initial position data tile every box. The comparison by a common interior cube and (5) is unchanged for tagged observables. For (2) the same comparison follows from the integral Lipschitz estimate with row coefficients $J_{ij}$ and diagonal row sums. Equivalently the infinite lattice solution repeats by the same label translations and periodization gives the finite one. Real analyticity for (2) follows from its uniformly bounded analytic kernels and the locally Lipschitz quadratic vector field on bounded complex sequences. Formula (6) is valid without symmetry. At preparation its scaled scalar coefficients at coincident copies have the same strict values for every $M\ge10$, as computed below. Their perturbations after division by $\epsilon$ are uniformly $O(\delta)$ by the row and maximum bounds, with no division by a vanishing coefficient. This proves the second assertion including for fixed $a$.

Finally (8)–(10) did not assume symmetry. For completeness, in passage to the continuous response with changed data the backgrounds in (9) must also be approximated. The continuous-position version of (2) on periodic continuous spin functions is well posed by the same bounds and preservation of unit length. Insert its samples into the lattice equation. The quadrature residual tends uniformly to zero over initial positions in a period cell by compact continuity after truncating the integrable tails. Gronwall gives uniform convergence, then convergence of the first two time derivatives by the equation and differentiated quadrature. The argument for (9) now applies with these converging backgrounds. Use the actual lattice mean-field extrema, which converge to the continuum ones. Equation (11) and the curvature argument give the third assertion. This reasoning allows any fixed number of narrow angular packets. It gives no lower bound on the size of the allowed perturbation as the age diverges.

## Independent coefficient computation

At age zero take the positive ring. Write $u=3/37$, $R^2=1-u^2$, $v=3/5$, and $\eta=\pm1$ for the sign of the other ring. Define
$$
 I_n=\int_{\mathbb R} k(x)^2\cos(nx)\,dx,\qquad
 W_\eta=(1-\eta v^2)^2+(1-v^2)^2/2 .
$$
The expression for $W_\eta$ follows by averaging the squared angular factor over the azimuths. Convolution of two triangles gives $2\pi I_n=8/3-n^2/4+n^3/32$ for $0\le n\le 4$. Thus $r_1=I_1/I_0=235/256$ and $r_2=I_2/I_0=23/32$. These integral moments hold also for the infinite-lattice quadrature with weight $a$ at spacing $2\pi/M$, $M\ge10$, since the transform of $k^2$ vanishes at and beyond frequency 8 and shifts are at most 2.

Divide the two quadratic error coefficients by $\epsilon I_0^3$. At $T=0$ the relative transverse phase is just the spatial offset up to sign. Formula (6) therefore gives, respectively,
$$
 -\frac{u W_-}{4}(1+u^2-R^2 r_1),\qquad
 \frac{R^2}{8}\sum_{\eta=\pm1}W_\eta
 \left[(1-\eta u^2)(r_1-1)-R^2\left(\frac{1+r_2}{2}-r_1\right)\right].
$$
Both are negative. At other fixed ages the phase offset acquires a direction-dependent constant. The same bandwidth bound still applies and strict signs follow by the open-offset argument in the main proof. These are short-time coefficients. Their purpose is to establish a nonzero analytic response, not to estimate a late peak by extrapolation.
