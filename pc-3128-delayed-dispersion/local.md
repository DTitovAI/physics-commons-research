# Local rigidity at bounded initial energy

PC‑3128 · Strengthening of the initial [bounded shear proof](proof.md)

## 1. Removing the uniform speed restriction

Keep the fixed smooth transverse force and fixed terminal time $t>0$ of that proof. Now allow $\sup_j\|a_j\|_{L^2}\le M$ only. Write $\nu_j\downarrow0$. For any one fixed $s<t$ suppose the **lifted** conditional laws of shear displacement converge weakly at points of a measurable transverse set $E$ of positive measure along the same sequence. Then the limiting laws are point masses for almost all $y\in E$. Even more, the displacements for **every** earlier time in $[0,t]$, with that terminal point, concentrate in measure over $E$ about a single straight path after removing the deterministic force term. No convergence outside $E$ is required. This conclusion is about a common terminal time.

The same statement holds for the original torus kernels whenever the lift can be recovered in the mean in the manner below. In particular:

* The bounded nonwrapping class of the first proof has this property for the one observed lag $t-s$. This also controls longer lags from the same terminal time, where wrapping is allowed.
* Take a unit longitudinal direction $e=(e_1,e_2,0)$ of irrational slope, and shears $a_j(x_3)e$, with common smooth nonzero force $f(x_3)e$. The original torus kernels at **any** fixed lag suffice, even with only the uniform energy bound. The field is perfectly periodic since it depends on $x_3$ alone. The map $v\mapsto ve\bmod\mathbb Z^3$ is injective on the line, with a continuous inverse on every compact image. There is no assertion of a continuous global inverse.
* For ordinary rational shear on the torus we retain the lift or the injective observation condition. The argument does not identify winding numbers from an arbitrary single wrapped law.

Let $Z_j(y)=\int_s^t (P_{\nu_j r}a_j)(y+\sqrt{2\nu_j/Sc}W_{t-r})\,dr$ and $g_j(y)=\mathbb E_W Z_j(y)$. Averaging yields $\int\mathbb E_W |Z_j|^2\,dy\le(t-s)^2M^2$. The terminal Brownian displacement and the fluctuation of the force about its deterministic shift go to zero in probability, uniformly in $y$. Hence convergence of the measured laws implies convergence of the corresponding laws of the $Z_j$ after removing that shift and changing the sign. For a subset of three-dimensional endpoints take transverse sections of positive longitudinal measure. After translating the terminal position away, the laws depend only on the transverse coordinate. Fubini gives the requisite set $E$.

The proof uses only $g_j\to g$ in $L^1(E)$. To derive this, clip the lift to $[-R,R]$ in the case of lifted convergence. In the irrational case extend the continuous inverse on that compact curve to a continuous function on the torus of norm at most $R$ by the continuous extension theorem. Its expectation approximates $g_j$ in $L^1(E)$ to within $2(t-s)^2M^2/R$, since the discrepancy is at most $2|Z_j|$ on $|Z_j|>R$. At fixed $R$ the expectations converge in $L^1(E)$ by bounded convergence. Thus $g_j$ is Cauchy in $L^1(E)$. In the bounded nonwrapping case a single compact inverse suffices. Extend $g$ by zero off $E$.

## 2. Selecting centers while retaining control of the tails

Let $d=1$ or 2 be the transverse dimension and $l_j=\sqrt{\nu_j}$. We show
$$
 \lim_j\int_E\mathbb E_W\min\left(1,
 \sup_{0\le b\le t}\left|
 \int_b^t (P_{\nu_j r}a_j)(y+\sqrt{2\nu_j/Sc}W_{t-r})\,dr
 -(t-b)\frac{g(y)}{t-s}
 \right|\right)\,dy=0. \tag{4}
$$
Suppose instead the integral stays above a positive constant along some subsequence. Then there are sets $B_j\subset E$ of measures bounded below by a common $p>0$ where the expectation is bounded below by a common positive constant. Put $w(z)=(1+|z|)^{-d-2}$. By spatial averaging,
$$
 \int dy\int_{\mathbb R^d}w(z)|a_j(y+l_j z)|^2 dz\le M^2\int w.
$$
Thus outside a set of measure less than $p/4$ the inner integral is bounded by a uniform constant. We can also impose a uniform bound on $|g(y)|$ at cost less than $p/4$.

For each fixed integer $R$ the following nonnegative expression tends to zero in $L^1(dy)$ on $E$:
$$
 \int_{|z|\le R}\Big[{\bf1}_{E^c}(y+l_jz)
 +{\bf1}_E(y+l_jz)|g_j(y+l_jz)-g(y)|\Big]dz .
$$
This follows by translation continuity of the indicator and of the zero extension of $g$ in $L^1$, and $L^1(E)$ convergence for the difference. Passing to a subsequence with $R$ increasing sufficiently slowly, choose $y_j\in B_j$ satisfying both uniform bounds and with these errors tending to zero for each fixed $R$. For example at index $m$ impose the error for radius $m$ smaller than $1/m$ on a set of complement less than $p/4$.

The lifted profiles $A_j(z)=a_j(y_j+l_jz)$ are bounded in $L^2(w\,dz)$. Extract a weak limit $A$ in that space and take $g(y_j)\to g_*$. Pairing with Gaussian kernels is continuous in this weak topology, uniformly for centers and positive times in compact sets. Indeed the kernels form a compact set in $L^2(w^{-1}dz)$. In particular
$$
 g_j(y_j+l_jz)\to\int_s^tP_{r+(t-r)/Sc}A(z)\,dr
$$
locally uniformly. By the small missing measure and small integrated error the right side is the constant $g_*$. The multiplier is strictly positive, so $A=g_* /(t-s)$ by the compact Fourier test argument in the first proof. Polynomial weighting guarantees temperedness.

## 3. Passing through the initial layer

Unlike the bounded case one must control the integral near zero time. By Cauchy–Schwarz on the weighted space, for $0<r\le t$,
$$
 |P_r A_j(z)|\le C_t(1+|z|)^{(d+2)/2}r^{-d/4}.
$$
This is the weighted dual norm of a heat kernel, obtained by the change of variable $x=z+\sqrt r\,u$. The singularity is integrable for either transverse dimension. On each continuous Brownian path on the compact interval, the rescaled centers are bounded. Thus the integrands converge in $L^1(dr)$ on that path to $g_* /(t-s)$. The supremum over lower endpoints in (4) is controlled by the integral of the absolute difference. Apply bounded convergence to the truncated error at the chosen centers. It tends to zero, contradicting $y_j\in B_j$.

This proves (4), including the assertion of concentration on all lags in measure. From convergence in measure one can extract almost-everywhere convergence along a further subsequence. Since the observed kernel was assumed to have a limit on the **original** common sequence, that limit is Dirac almost everywhere on the observed set. The proof gives no pointwise convergence of an unobserved lag along the full sequence.

## 4. Application to the example and a limitation

The large-amplitude sine in [§4](proof.md) can also be used in the irrational direction, with profile depending on $x_3$. The limiting continuous-time random variable remains the same. Thus in that geometry there is a genuine difference between all bounded initial energies, which give rigidity under conditional convergence, and an explicit sequence with divergent initial energy allowing a common non-Dirac limit. No sharp universal growth threshold for unbounded energies is claimed.

The method transports the scale-local analysis of [PC‑714, issue 647](https://github.com/OpenRSI-Foundation/physics-commons/issues/647) to observations on an arbitrary measurable subset. Here the centers may move with viscosity. Keeping the weighted tail bound while selecting bad centers replaces a pointwise speed bound. It avoids assuming compactness of the initial sequence at its own diffusion length. The material equation for the shear is linear. In a general flow the acceleration due to pressure prevents this convolution inverse from being applied directly.
