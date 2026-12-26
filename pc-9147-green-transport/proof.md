# The correlation term for the Green kernel on a closed manifold

## 1. Claim, inputs and conventions

Let $M$ be a connected compact smooth Riemannian manifold without boundary of dimension $d\ge3$. Write $dx$ for Riemannian volume, $V=|M|$, $p=2-2/d$, and let $\rho\ge0$ have integral one and belong to $L^p(M)$. For a point process of intensity $f\,dx$ set
$$
 D_H={\mathbb E}\sum_{i\ne j}H(X_i,X_j)-\iint H(x,y) f(x)f(y)\,dx\,dy .
$$
Pairs are ordered. Independent superposition adds these quantities. With exactly $N$ points one can permute them uniformly, so specifying intensity $N\rho$ is equivalent for this optimization to requiring marginal $\rho$ in each slot.

Let $G$ be the inverse kernel of $-\Delta$ with its constant mode deleted. For the Euclidean kernel
$$
 W(z)=\int_0^\infty q_s(z)\,ds
 =\frac{|z|^{2-d}}{(d-2)|S^{d-1}|},\qquad
 q_s(z)=(4\pi s)^{-d/2}e^{-|z|^2/(4s)}
$$
use the positive constant $C_d$ of [Cotar and Petrache, Theorem 1.1, equations (1.1), (1.3), (1.8)](https://arxiv.org/abs/1706.06008), i.e. their $C(d-2,d)$ divided by $(d-2)|S^{d-1}|$. We use precisely their Euclidean result that for intensity $m f$ with fixed probability density $f\in L^p(\mathbb R^d)$ the infimum of $D_W$ divided by $m^p$ tends to $-C_d\int f^p$, both for integer fixed count and for random count of mean $m$. In the latter problem disintegration by count and permutation give the grand-canonical plans of that theorem. The manifold extension is raised in their Remark 1.3(a).

**Theorem.** For exactly $N$ points of intensity $N\rho$,
$$
 \lim_{N\to\infty} N^{-p}\inf D_G=-C_d\int_M \rho^p\,dx .
$$

The proof uses standard analytic results in the following forms. The compact-manifold heat kernel $P_t$ of $\Delta$ has the Gaussian upper bound $C t^{-d/2}\exp(-c\,{\rm dist}^2/t)$ for $0<t\le1$, exponential convergence to $1/V$ thereafter, and the normal-coordinate limit
$h^dP_{h^2s}(x,\exp_x(hz))\to q_s(z)$, uniformly for bounded $z$, $s$ in compact subsets of $(0,\infty)$ and $x\in M$. These are the usual heat kernel estimates and leading heat parametrix on a closed smooth manifold. Hence $G=\int_0^\infty(P_t-1/V)\,dt$ is bounded below and $G(x,y)/W({\rm dist}(x,y))\to1$ uniformly at the diagonal (scale $t$ by distance squared and use the Gaussian bound). Its form on densities is nonnegative by the semigroup identity. All mean energies used below are finite by the local Hardy–Littlewood–Sobolev inequality, since $p\ge 2d/(d+2)$. We also use the $L^p$ maximal theorem, Lebesgue differentiation, weak compactness of tight probability laws, and the Bochner–Schwartz theorem for positive definite tempered distributions.

## 2. A stationary comparison in flat space

Suppose $\eta$ is a stationary locally finite random counting measure on $\mathbb R^d$ of finite intensity $\lambda$, with locally finite second moments. Put
$$
 e_s={\rm Var}[(q_{s/2}*\eta)(0)]-\lambda q_s(0).
$$
Then
$$
 \int_0^\infty e_s\,ds\ \ge -C_d\lambda^p. \tag{1}
$$
Indeed the reduced ordered factorial second moment measure $\alpha$ is specified by
$\mathbb E\sum_{i\ne j}F(z_i,z_j)=\int dx\int\alpha(du)F(x,x+u)$
by translation invariance. Its mass on every unit cube is bounded uniformly by Cauchy–Schwarz on counts. Thus $e_s=\int q_s\,d\alpha-\lambda^2\ge-\lambda^2$, and also $e_s\ge-\lambda q_s(0)$. We can assume $\lambda>0$ and the integral finite. In particular $\int_0^1\int q_s\,d\alpha\,ds<\infty$.

The covariance distribution $\Gamma=\lambda\delta_0+\alpha-\lambda^2du$ has positive spectral measure $\sigma$, normalized by
$\langle\Gamma,\varphi\rangle=\int\widehat{\varphi}(k)\,d\sigma(k)$ for even Schwartz tests, using $\exp(-ik\cdot x)$. Positivity follows by taking variances. Hence
$$
 \int e^{-s|k|^2}d\sigma={\rm Var}[(q_{s/2}*\eta)(0)],\qquad
 \int M_1(k)d\sigma<\infty,\quad M_1(k)=e^{-|k|^2}/|k|^2 .
$$
The last assertion follows by integrating over $s\ge1$. There is no atom at zero. Also $\sigma(B_r)=O(r^d)$ for $r\ge1$ by testing at $s=r^{-2}$ and using the unit-cube bound on $\alpha$.

Take a nonzero smooth compactly supported $0\le\chi\le1$. Keep each point independently with probability $\chi_R(x)=\chi(x/R)$. Divide the resulting $D_W$ by $V_R=\int\chi_R^2$. The reduced factorial integral and the background integral both acquire the factor
$$
 A_R(u)=V_R^{-1}\int\chi_R(x)\chi_R(x+u)\,dx\in[0,1].
$$
It tends to one. For $0<s\le1$, dominated convergence applies by the preceding integrability. For $s\ge1$, the diagonal subtraction remains exactly $\lambda q_s(0)$ since $A_R(0)=1$. The integrated covariance term is
$$
 \int (K_R*M_1)(k)\,d\sigma(k),\qquad
 K_R(k)=\frac{|\widehat\chi_R(k)|^2}{(2\pi)^d V_R}.
$$
This follows first for each $s$ by Fourier transformation of $q_s A_R$, then by Tonelli. Here $K_R=R^d K_1(R\,\cdot)$ is a Schwartz probability kernel. Off zero the convolution tends to $M_1$. Uniformly for $R\ge1$, it is bounded by $C|k|^{-2}$ for $0<|k|\le1$, and by $C(e^{-|k|^2/4}|k|^{-2}+|k|^{-d-1})$ for $|k|\ge1$. To see this, split the integral in $z$ at $|z|=|k|/2$ with integrand $M_1(z)K_R(k-z)$. Inside use $\sup_{|w|\ge|k|/2}K_R(w)\le C|k|^{-d}$ (or $C|k|^{-d-1}$ for large $k$) and local integrability of $|z|^{-2}$. Outside use the maximum of $M_1$. Both bounds are integrable against $\sigma$ by the two estimates above. Thus $D_W/V_R\to\int e_s ds$.

The retained intensity is $\lambda\chi_R$. Dilating by $1/R$ gives a fixed probability profile $\chi/\int\chi$ with mean count $\lambda R^d\int\chi$. By the Euclidean grand-canonical theorem and $dp+2-d=d$, the limit is at least
$-C_d\lambda^p\int\chi^p/\int\chi^2$.
Approximating the indicator of a unit cube by such masks gives (1). Neither ergodicity nor a rate in the Euclidean theorem is required.

## 3. Lower bound by a volume-rooted limit

Set $h=N^{-1/d}$ and let $x$ range over $M$. For $t=h^2s$ put
$$
 Z_N(x,s)=h^d\sum_i P_{t/2}(x,X_i),\qquad
 m_N=\mathbb E Z_N=P_{t/2}\rho,\qquad
 b_N=h^d\int P_{t/2}(x,y)^2\rho(y)\,dy .
$$
By the semigroup property and $h^2 N^2=N^p$,
$$
 N^{-p}D_G=\int_0^\infty\left[\int_M({\rm Var}\,Z_N-b_N)\,dx+h^d/V\right]ds . \tag{2}
$$
The last term restores the deleted constant for the $N$ diagonal terms. One may first truncate the heat integral at both ends and then use positivity at short times and exponential convergence at long times.

Write $U=C\mathcal M\rho$ for a constant times the centered maximal function over geodesic balls, including the entire manifold. For $t\le1$, $m_N\le U$ by Gaussian annuli and $b_N\le C s^{-d/2}U$. Removing the self terms from $\mathbb E Z_N^2$ leaves a nonnegative pair sum. Thus
$$
 {\rm Var}\,Z_N-b_N\ge -C\min(U^2,s^{-d/2}U).
$$
The integral of the minimum in $s$ is a constant times $U^p$, integrable even when $\rho$ is not square integrable. For $t>1$ the integrated-in-$x$ bracket in (2) is bounded below by $-C h^d e^{-ct}$ by dropping the variance and combining the two diagonal terms. This tail costs $O(h^{d-2})$.

Take a sequence approaching the liminf with bounded scaled costs (independent sampling gives a nonpositive upper bound). Then for every fixed compact time interval inside $(0,\infty)$ the integrals of $\mathrm{Var}\,Z_N$ over that interval and $M$ are uniformly bounded by (2), the preceding negative bound and the bound on $b_N$ there.

Choose an independent root with law $dx/V$. Choose orthonormal frames smooth on the interiors of a finite chart partition with null boundaries. In a fixed normal ball of radius smaller than the injectivity radius, record the counting measure $\eta_N$ of the coordinates $h^{-1}\exp_x^{-1}X_i$ in that frame. The laws of $(x,\eta_N)$ are tight for vague convergence. In detail, for each fixed radius $B$ the local count is at most $C_B Z_N(x,s)$ for every $1\le s\le2$ and large $N$, by the heat limit. The integral of $\mathbb E Z_N^p$ on that interval is bounded using the variance bound, $p<2$ and $m_N\le U$. Therefore the counts have bounded $p$-moments under the rooted law. Markov's inequality and exhaustion by balls give tightness and uniform integrability of each local count. Pass to a subsequence and disintegrate the limit as $(dx/V)\,\mathcal L(\eta_x)$.

We give details of the identification.

* For a compactly supported continuous test in the tangent coordinates, its conditional first moment before passage to the limit is the integral of the test against $\rho(\exp_x(hz))J_x(hz)\,dz$, where $J_x$ is the normal volume Jacobian. Differentiation gives convergence for almost every root to the integral against $\rho(x)\,dz$, with a bound by a multiple of $U(x)$. Testing also against continuous functions of the root and using uniform integrability proves the conditional intensity.
* For fixed vector $v$ move the root on a chart by $x\mapsto\exp_x(hv)$ in its smooth frame. On compact subcharts this is a near-identity change of variables with Jacobian $1+O(h)$. On bounded rescaled balls the new coordinates equal $z-v+O(h)$ uniformly. Test with a continuous root function supported inside a partition interior and a Laplace functional of a nonnegative smooth compactly supported test. The change in its argument from the coordinate error has expectation $O(h)$ by the count bound. Changing the root variable then gives equality in the limit for the translated and original functionals. A countable determining family and rational $v$, followed by continuity, give conditional stationarity almost everywhere.
* For fixed $s>0$, under the rooted law, $Z_N$ converges in distribution jointly with $x$ to $(q_{s/2}*\eta_x)(0)$. Use first a smooth cutoff at rescaled radius $B$ and the heat limit. The omitted expectation is bounded by $C_s e^{-c_s B^2}$ uniformly for large $N$ by integrating the Gaussian upper bound in the root for each particle. The limit has the analogous tail by intensity. Also $m_N\to\rho$ in $L^1(dx)$, hence jointly in law with these variables by approximating $\rho$ by continuous functions of the root. Finally $\int b_N dx=h^d\int P_t(y,y)\rho(y)dy\to q_s(0)$.

Apply lower semicontinuity to $(Z_N-m_N)^2$ for each $s$, then Fatou with the integrable lower bound in (2) on $s\le h^{-2}$, extending this part by zero. The other tail has vanishing negative part after integration in $x$. The result is
$$
 \liminf N^{-p}D_G\ge
 \int_M dx\int_0^\infty
 \left({\rm Var}[(q_{s/2}*\eta_x)(0)]-\rho(x)q_s(0)\right)ds .
$$
Indeed the integrand on the right is bounded below by $-\min(\rho^2,\rho q_s(0))$ by the same self-term argument. Its variance is integrable on $M\times[1,2]$ by the finite-interval bound. At almost every root a finite second moment of one Gaussian reading implies finite local count second moments by positivity on compact sets. Hence (1) applies and gives the lower bound.

## 4. Fixed-count recovery

Let $a_k$ be the optimal $D_W$ in the Euclidean unit cube for exactly $k$ particles with uniform marginals. Then $a_k\le0$ by independent sampling and $a_k/k^p\to-C_d$. Set $a_0=0$. For fixed $k\ge1$, a probability density $f$ on that cube with $\|f-1\|_p\le\delta<1/2$ admits a plan with
$$
 D_W\le a_k+o_{\delta\downarrow0}(1). \tag{3}
$$
Take $\delta>0$ and an optimal uniform plan (compactness and lower semicontinuity). Independently conditional on the points, retain a coordinate at $z$ with probability $u(z)=(1-\delta)\min(1,f(z))$. Replace each rejected coordinate with a fresh independent draw from $g=(f-u)/r$ where $r=1-\int u$. Each new marginal is exactly $f$. We have $\delta\le r\le2\delta$ and $\|g\|_p\le C$. The extra rejection prevents a small denominator.

In any pair, old-old energy can only decrease. The two rejection events can be dependent, but have joint probability at most $r$, so new-new energy is $O(r)$ by Hardy–Littlewood–Sobolev. For old-new the measure of the retained coordinate on this event is dominated by volume and has mass at most $r$, independently of the fresh draw. Its potential is bounded by $C r^{2/d}$ by splitting at radius $r^{1/d}$. The background changes by $O_k(\delta)$ by the same bilinear inequality. This proves (3), with a uniform bound on pair and background costs for bounded $k$.

Fix $S>1$, $0<a<b<\infty$ and a metric tolerance $\epsilon>0$. Take a finite partition up to null boundaries into domains relatively compact in volume coordinates with metric within $\epsilon$ of the Euclidean metric. For instance, start with orthonormal normal coordinates, replace the last coordinate by the integral of the volume Jacobian in that variable from zero, and shrink the charts. The derivative at the center is the identity. Take a finite cover by smaller boxes, subtract earlier boxes and discard the boundaries. Tile each interior by grid cubes of side $\ell=Sh$, keeping only full cubes. In such a cube $Q$ let $\bar\rho_Q$ be the volume average. Retain cubes with
$$
 a/2\le\bar\rho_Q\le2b,\qquad
 \left(|Q|^{-1}\int_Q|\rho/\bar\rho_Q-1|^p\right)^{1/p}\le\delta.
$$
Use $k_Q=\lfloor S^d\bar\rho_Q\rfloor$ particles with single-coordinate density $\rho/\int_Q\rho$ on each retained cube. After rescaling to unit side the density is precisely $f=\rho/\bar\rho_Q$ in these coordinates. The kernel $\ell^{d-2}G$ differs from $W$ there by at most $(C_d'\epsilon+o_N(1))W$ pointwise off the diagonal, uniformly for these cubes. Indeed the minimizing geodesics stay within the larger charts for small enough $\ell$ and the diagonal comparison in Section 1 applies. Hence the block has
$$
 D_G\le\ell^{2-d}\left[a_{k_Q}+o_{\delta\downarrow0}(1)+O_{S,b}(\epsilon)+o_{N\to\infty}(1)\right] .
$$
Here $S,b$ are fixed in the continuity error too. Use independent blocks. The unused intensity is nonnegative and has integer mass $N-\sum k_Q$. Fill it exactly by that number of independent draws from the normalized remainder, doing nothing if it is zero. Their $D_G$ is nonpositive by positivity of the Green form. This handles boundaries, rejected cubes, and all fractional counts together.

Since $N^{-p}\ell^{2-d}=\ell^d/S^{dp}$, the main scaled upper estimate is the integral of $a_{k_Q}/S^{dp}$ on retained cubes and zero elsewhere. Almost every $x$ with $a\le\rho(x)\le b$ is eventually in a retained cube, by $L^p$ differentiation. There $\liminf k_Q\ge S^d\rho(x)-1$, so no continuity of rounding is needed. Fix $0<\tau<C_d$. For all sufficiently large fixed $S$ depending on $a,\tau$, $a_k\le-(C_d-\tau)k^p$ throughout the relevant large-count range. Applying Fatou to the negatives and taking $N\to\infty$, then $\epsilon,\delta\downarrow0$, gives
$$
 \limsup N^{-p}\inf D_G
 \le -(C_d-\tau)\int_{\{a\le\rho\le b\}}(\rho-S^{-d})_+^p\,dx .
$$
The displayed bound is independent of the partition. Send $S\to\infty$, $\tau,a\downarrow0$, and $b\to\infty$. This matches Section 3 and proves the theorem.

The Gaussian variance and exact marginal correction have precedents in [the planar logarithmic calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7326), and freezing the metric locally in [the chordal sphere calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/4425). No conclusion of either submission is an input to this proof.
