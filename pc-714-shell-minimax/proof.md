# Sharp prediction of nonlinear transfer from a covariance and one fourth moment

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Proposed partial result for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Written with OpenAI Codex. The computer-assisted argument includes [a coefficient and convergence certificate](certificate.md), [an extremum certificate](edge.md) and [the exact verification program](verify.py).

## 1. Data and target

Work on the $2\pi$-periodic three-torus with normalized volume, no forcing, $T=1/4$ and $0<\nu\le10^{-6}$. The projected Navier–Stokes equation is
$$
 \partial_t u=\nu\Delta u+N(u),\qquad N(u)=-\mathbb P[(u\cdot\nabla)u],
$$
with $\mathbb P$ the solenoidal projection. Use spatially translation-invariant initial laws with **kinetic energy exactly $3/4$ in every sample**. Impose the entire initial two-point tensor
$$
 \mathbb E\,u_i(0,s)u_j(0,s+h)
 =\tfrac12\operatorname{diag}(\cos h_3,\cos h_1,\cos h_2)_{ij}.                 \tag{1}
$$
This holds for almost every $s,h$ or as a spatially averaged identity. It is an uncentered moment; it implies zero spatial mean in every sample up to a null set. The energy constraint is additional to the covariance. The viscosity is known. The ensemble is otherwise arbitrary.

Let $P_1$ select $|k|=1$. Predict the expectation of the scalar
$$
 F_t=-\int_0^t\langle P_1u,P_1N(u)\rangle\,ds
     =\frac34-\frac12\|P_1u(t)\|_2^2-\nu\int_0^t\|P_1u(s)\|_2^2\,ds.       \tag{2}
$$
The last equality uses the initial support established below. This is the net nonlinear energy leaving the first shell, with direct viscous loss in that shell removed. It is not the amount remaining in higher shells at time $t$. The sign convention is outward. We consider every Leray–Hopf solution. The series certificate below gives a smooth solution throughout this horizon, so weak–strong uniqueness makes the forecast unambiguous for each individual initial velocity.

For observations $\mathcal O$ write
$$
 \mathcal R(\mathcal O)=
 \inf_f\ \sup_{\mu}\big|\,f(\mathcal O(\mu))-\mathbb E_\mu F_T\,\big| ,
$$
where $\mu$ ranges over all laws above and $f$ over single-valued prediction rules. This error is in raw energy units. To express it in percentage points of the initial energy multiply by $400/3$. This worst-case error applies across laws. It does not describe a relative error divided by the unknown transfer.

## 2. Results

**Theorem 1.** Let $F_t(x,y,z)$ denote (2) for the wave amplitudes of §3, with $x+y+z=3$. For every $0<t\le T$ the unique maximizing squared amplitudes are $(1,1,1)$ and the only minimizers are the three permutations of $(3,0,0)$. Here uniqueness is modulo arbitrary wave phases. All values between zero and the maximum are attainable as expectations under (1). The optimal prediction from (1) alone is half the maximum. Write $R_2$ for its worst-case absolute error at $T$. Then
$$
 R_2=\tfrac12 F_T(1,1,1),\qquad
 1.52850720 < (400/3)R_2 < 1.52860721 .
$$

**Theorem 2.** In addition to (1) supply the single scalar $m_4=\mathbb E|u(0,0)|^4$. The optimal worst-case error $R_4$ is the same as if one supplied **all** initial joint moments through order four, at all spatial positions. Put
$$
 G(a)=F_T(a,3-a,0),\quad
 \Delta(a)=\tfrac12[G(a)-G(3-a)].
$$
There is a unique maximizer $a_*$ of $\Delta$ on $[0,3/2]$. With $b_*=3-a_*$ one has
$$
 \begin{aligned}
 0.63396599 < a_* < 0.63396601,\qquad
 R_4&=\Delta(a_*),\\
 0.01558439 < (400/3)R_4 &< 0.01558448,\qquad
 98.078815 < R_2/R_4 < 98.085761 .
 \end{aligned}
$$
The numbers enclose all the indicated viscosities. The exact extremizers, coefficients and values can depend on $\nu$. The same two risks apply after additionally supplying odd orders through three or five, respectively.

An optimal rule for the second problem predicts, in raw units,
$$
 \widehat F=c_\nu(27/2-4m_4)+d_\nu,\quad
 c_\nu=\frac{G'(a_*)-G'(b_*)}{2(b_*-a_*)},\quad
 d_\nu=\frac{G(a_*)+G(b_*)}{2}-c_\nu a_*b_* .                           \tag{3}
$$
Even the fixed coefficients $c_0=0.007675965$ and $d_0=0.000001174$ give error below **0.015594 percentage points**, an improvement by a factor greater than 98 over the best covariance-only risk. With absolute error at most $0.001$ in the supplied dimensionless $m_4$, this rounded rule gives error below **0.0197 percentage points**. These bounds assume the energy and covariance constraints are exact. The rounded coefficients denote rational approximations for all the allowed viscosities, not the values of (3) at inviscid flow.

**Theorem 3.** For these starts there are also convergent finite-order predictions of the covariance tensor, shell energies and instantaneous nonlinear transfers with explicit geometric error bounds, uniformly for $0\le t\le T$ and the stated viscosities. See §6. The first two theorems concern the sharper minimax problem at low order. No singular-data construction is used in any theorem.

## 3. Reduction to three variables

By (1), the expected squared Fourier amplitude of component $i$ vanishes except at the two frequencies $\pm e_{i-1}$, with cyclic indexing. This follows by integrating the diagonal correlation against characters. Nonnegativity, followed by a countable intersection of full-measure sets, forces precisely that support restriction for almost every sample. Real-valuedness gives
$$
 u(0,s)=
 (r_1\sin(s_3+\theta_1),r_2\sin(s_1+\theta_2),r_3\sin(s_2+\theta_3)).
$$
Write $(x,y,z)=(r_1^2,r_2^2,r_3^2)$ with $r_i\ge0$. The energy constraint gives $x+y+z=3$, and (1) gives $\mathbb E x=\mathbb E y=\mathbb E z=1$. Conversely any such distribution on the closed triangle together with independent uniform phases realizes (1). Indeed translation averaging acts independently on the three phases. It leaves any translation-invariant law unchanged and permits this representation even when some amplitudes vanish. In particular the third and all other odd initial moments vanish. Translation covariance of the evolution implies that the phases do not affect (2).

Put $p=xy+yz+zx$. Conditioning on the amplitudes and averaging the phases gives
$$
 \mathbb E_\theta|u(0,0)|^4
  =\tfrac38(x^2+y^2+z^2)+\tfrac12 p
  =\tfrac{27}{8}-\tfrac14p,\qquad 0\le p\le3.                          \tag{4}
$$
Every joint moment through order four is determined by the moments of $x,y,z$ through degree two. Only products with an even number of factors of each component survive phase averaging. Cyclic permutation of components together with coordinates preserves (2). Thus each point of the triangle, randomized uniformly over its three cyclic orientations, yields an admissible law with the same transfer as the given point. This symmetry is cyclic. Interchanging two components alone need not preserve the transfer.

## 4. Maximization and the first risk

For $\rho=t/T$ the [series certificate](certificate.md) gives a polynomial $H_t(x,y,z)$ whose degree-two part is $\rho^2p/128$. The sum of absolute values in each Hessian row for all its higher-degree terms together on the triangle is bounded by $0.0035\rho^2$. The exact remainder $F_t-H_t$ extends holomorphically in the squared amplitudes to $\sum |x_j|<4$, is continuous on its closure, and has modulus at most $10^{-5}\rho^2$ there. Restrict it at a real point of the triangle to the line in any real unit tangent direction $v$. Since $\sum|v_i|\le\sqrt3$, the disk of radius $1/\sqrt3$ in that parameter lies in the stated domain up to the boundary. Cauchy's estimate, taking the radius from below, bounds the second directional derivative by $6\cdot10^{-5}\rho^2$.

On the tangent plane $\sum v_i=0$, the Hessian of $p$ has quadratic form $-\sum v_i^2$. The polynomial remainder is real symmetric in its Hessian indices, so the row bound controls its operator norm. Therefore
$$
 D_v^2 F_t \le \rho^2(-1/128+0.0035+0.00006)<-\rho^2/250
 \qquad (0<t\le T).                                                    \tag{5}
$$
The three vertices give single shear waves, exact heat solutions with zero transfer. Strict concavity implies positivity everywhere else. Averaging the three cyclic images of any other point than the center strictly increases the transfer, proving the maximum. Cyclic randomization from §3 and mixing probability laws attain the endpoints and every intermediate expected value without changing (1). The midpoint of this interval is minimax, since at least one of the two endpoint errors is at least half the interval length. The [numerical certificate](verification.txt) evaluates $H_T(1,1,1)$ with the sharper real-domain error from the series proof. This proves Theorem 1.

## 5. Matching lower and upper bounds with the extra observation

The [edge and interior certificate](edge.md) proves
$$
 \left|F_T(x,y,z)-c_\nu p-d_\nu\right|\le \Delta(a_*)                  \tag{6}
$$
on the entire triangle, with the positive and negative extremes at $(a_*,b_*,0)$ and $(b_*,a_*,0)$ respectively. Taking expectations and applying (4) proves the upper bound in Theorem 2.

For the converse, randomize the two indicated points separately by cyclic permutations and independent uniform phases. Both give the same first moments in $x,y,z$, each square has expectation $(a_*^2+b_*^2)/3$, and each mixed product of distinct coordinates has expectation $a_*b_*/3$. Thus their initial joint moments through order five coincide, at arbitrary sets of positions. Yet (2) differs by $2\Delta(a_*)$. No rule seeing even this larger observation can have smaller worst-case error than (3). This is a worst-case result over all input values, not a claim of identical conditional uncertainty for each observed fourth moment.

For the rounded rule, $|c_\nu-c_0|<2\cdot10^{-8}$ and $|d_\nu-d_0|<10^{-8}$ by the edge proof. Add $3(2\cdot10^{-8})+10^{-8}$ to the raw error. A measurement error bounded by $\epsilon$ in $m_4$ adds at most $4c_0\epsilon$. The displayed percentage guarantees and ratios follow by rational arithmetic.

## 6. Controlled predictions of increasing order

Here is a separate use of the amplitude expansion $u=\sum_{n\ge1}U_n$ from [the series proof](certificate.md). $U_n$ has amplitude degree $n$, Fourier support $|k|_1\le n$, and uses only finite heat convolutions of earlier coefficients. For squared amplitudes of complex absolute sum at most 4, the sum of the degree-wise Fourier absolute norm bounds is at most 6. For the smaller radius $7/2$ the corresponding sum with an extra factor $|k|$ is at most 90. Indeed each homogeneous term gains $(\sqrt{7/8})^n$ and $n(\sqrt{7/8})^n\le\sum_{j\ge1}(15/16)^j=15$.

Joint two-point products are averaged over the initial phases. A sign change of any single amplitude is a phase shift by $\pi$, so only even powers of each amplitude survive. The same applies to shell energies and to the scalar products of a mode with its nonlinear term. Equivalently for the analytic expansion use the bilinear pairing between opposite modes and group by total amplitude degree. At radius $7/2$ the sum of absolute bounds over all degrees is at most

* $36$ for the matrix two-point covariance in Frobenius norm, uniformly over positions (also for two times in the interval),
* $18$ for the energy spectrum in the sum of absolute values over shells,
* $3240$ for the instantaneous nonlinear shell inputs in that same sum norm, since $6^2\cdot90=3240$ bounds the trilinear product with one derivative.

For real data of radius 3, omitting terms of total amplitude degree greater than $2d$ therefore costs at most the respective constant times $(6/7)^{d+1}$. Only degrees $2j$ occur, and each gains the factor $(6/7)^j$ by homogeneity. These are conservative estimates. A time integral costs at most a further factor of the interval length. The truncated terms are polynomials in $x,y,z$ of degree at most $d$. Their expectations are supplied by initial moments of order at most $2d$, for instance from even component powers at one point after dividing by the known positive phase factors. The recursion and time integrals have computable coefficients for computable viscosity and times, by finite repeated integration of polynomial and exponential functions with controlled error. No stationarity in time, fitted damping or unproved closure assumption is needed.

These bounds concern the specified input family and horizon. In particular (1) rules out extra modes by positivity, not by dropping them during evolution. The solution immediately generates higher modes in general. We do not infer a closure for arbitrary initial spectra, the behavior on an indefinite time horizon, or a universal gain from a fourth moment in general turbulence.

## 7. An isotropic version on the whole space

Start from any distribution of points on the energy triangle, with uniform independent phases as above. Extend each smooth periodic solution periodically to $\mathbb R^3$ and apply an independent Haar matrix $O\in O(3)$, mapping $u(t,s)$ to $O u(t,O^\top s)$. This gives a homogeneous isotropic unforced solution law with energy per unit volume. Use the per-cell definition of the transfer, equivalently the net nonlinear input with opposite sign at the radial shell $|\xi|=1$ per unit volume. The lattice has no other radii in an open neighborhood of 1, uniformly in $O$, so the same observable is obtained by a smooth radial multiplier equal to one there and zero on all other lattice radii. Translation averaging converts the corresponding products at a point into cell averages. Orthogonal transformations commute with the equation and radial projection.

All the rotated ensembles have the **same** initial tensor, even without the condition on the three individual means of $x,y,z$. Indeed conditional on the direction $\omega$ of each wave vector, the polarization is uniform on the perpendicular unit circle, giving conditional second tensor $(I-\omega\omega^\top)/2$. With uniform probability measure $d\sigma$ on the sphere this gives
$$
 R(h)=\frac34\int_{\mathbb S^2}(I-\omega\omega^\top)\cos(\omega\cdot h)\,d\sigma(\omega).
$$
Here each phase contributes a factor $1/2$ and the three squared amplitudes sum to 3. The speed fourth moment (4) and per-sample transfers are unchanged. The same upper bounds apply to every distribution on the triangle. The lower examples in §§4–5 still have equal observations, since applying the same independent rotation to matched tensors preserves their equality. Thus the exact two minimax risks carry over to this isotropic subclass. In particular the order-four rule itself requires only $m_4$.

The approximation bounds for covariance and radial energies and transfers carry over by averaging. They apply directly given the underlying amplitude moments. To use only rotation-averaged initial multipoint tensors through order $2d$, write each sample's initial field as the Fourier transform of its finite vector measure on the sphere (at most six atoms, total variation at most 3). The order-$q$ tensor as a function of all positions is the Fourier transform of the expected $q$-fold tensor product of that measure, which it uniquely determines. Each degree-$q$ term of the truncated observables is the integral of a known bounded kernel against this product measure before expectation. This follows inductively by adding frequencies in each interaction, multiplying by the heat multiplier and projected divergence, and integrating in time. The projected divergence vanishes at zero frequency and is continuous there. Shell selection uses smooth multipliers separating the finitely many relevant lattice radii. Thus taking expectations needs only the corresponding expected measures. One may also approximate continuous kernels on the compact product of spheres by finite sums of characters, allowing additional quadrature error controlled by $3^q$ times the uniform kernel error.

The rotation is global in each realization. Neither spatial mixing nor a continuous radial spectrum is claimed here. These are restrictions of the isotropic example, distinct from the mixing constructions proposed in [issue 641](https://github.com/OpenRSI-Foundation/physics-commons/issues/641).
