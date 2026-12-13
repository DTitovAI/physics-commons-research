# 4. How finite observations suffice

The heat gain here is two powers of an omitted fast frequency. Counting only the energy hidden at time zero would yield no uniform decay at all. All estimates use the [profile](frame.md) including repeated feedback. We do not compare physical trajectories by differentiating the large phase with respect to the data.

## An integrated difference estimate

Use $\rho,\lambda,d$ from [Section 2](bounds.md). Put
$$
 \eta=\rho-1/2,\qquad
 b_d(s)=\frac{\lambda d}{\sqrt s+1/(\lambda d)},\quad
 \beta_{h,r}(s)=b_d(s)+r^2 .
$$
Let $Y$ sum $\int e^{\eta d}|U|_{h,r}\,ds$ and $Z_0$ sum $\int e^{\eta d}|f|_{h,r}/\beta_{h,r}\,ds$. For $q$ use the zero block. The heat integral maps $Z_0$ to $Y$ with uniform norm, by interchanging the time integrals. Indeed
$$
 \int_s^T e^{-2\lambda d(\sqrt t-\sqrt s)-c r^2(t-s)}dt
 \lesssim 1/\beta_{h,r}(s). \tag{12}
$$
Discard the fast decay and substitute $\sqrt t-\sqrt s$ to get $C(\sqrt s/(\lambda d)+1/(\lambda d)^2)$. Separately use fast decay for $r>0$ and take the smaller bound. Notice $b_d\gtrsim d/T$ and $b_d\gtrsim\lambda^2d^2$ if $\sqrt s\le1/(\lambda d)$.

We prove that two profile solutions with initial data in the fixed ball obey
$$
 \|\delta V\|_Y+\|\delta q\|_Y
 \le C_B\sum_{h,r}\frac{e^{3d/2}|\delta V^0|_{h,r}}{\lambda^2 d^2+r^2}. \tag{13}
$$
This includes complex profiles. Every strong factor has a spare exponential $e^{-|h|/2}$ relative to the weak weight, so fixed powers of its slow frequency can be spent. The slope ball in Section 2 can be made as small as needed below. Constants for velocity bounds depend on $B$.

### The two advection orders

In (3) subtract the conservative forms. Let one block at $h_1,r_1$ be the difference, and the block at $h_2,r_2$ a strong field. Write $h=h_1+h_2$, $d=1+|h|$, $b=b_d(s)$, $R_i=\max(1,r_i)$, $R=\max(1,r)$. Before summing inputs, omit the input weights and the strong supremum. The block factor is
$C_r=\min(\sqrt{R_1},\sqrt{R_2},\sqrt R)$
as in Section 2. For horizontal divergence (here all three slow directions), the required sum over possible outputs is at most a constant times
$$
 \sum_r \frac{d\, C_r}{(b+r^2)\sigma_2}.
$$
At $\sqrt s\le1/(\lambda d)$, sum $\sqrt R/(b+r^2)$ over dyadic blocks to get $O(b^{-3/4})$ including zero. Thus the cost is at most $C\lambda^{-3/2}$. Otherwise sum $C_r\lesssim\sqrt{R_2}$ in the sense of the block convolution estimate. The cost is at most $C(d/b)s^{-1/4}\lesssim s^{1/4}/\lambda$.

When $A$ acts on the strong factor the fast divergence has cost
$$
 C\sum_{r>0}\frac{r\,d_2 C_r}{(b+r^2)r_2\sigma_2}
$$
for $r_2>0$. Absorb $d_2$ by the spare exponential and use $\sum_{r>0}r/(b+r^2)\lesssim b^{-1/2}$ and $C_r\le\sqrt{r_2}$. This is $O(\sqrt T)$.

When $A$ acts on the difference, $r_1>0$ and $d_1\le d d_2$. After the same absorption the cost is
$$
 C\sum_{r>0}\frac{r d\, C_r}{(b+r^2) r_1\sigma_2}.
$$
In the early case the dyadic sum is $O(d/\sqrt b)=O(1/\lambda)$ since $C_r/r_1\le1$. In the other case separate $r\le 4r_1$ and $r>4r_1$. On the first set use $r/r_1\le4$ and the horizontal estimate. On the second, $r$ and $r_2$ are comparable with boundedly many outputs, $r/\sigma_2\lesssim1/\sqrt s$, so $d/(b\sqrt s)\lesssim1/\lambda$ suffices. This proves
$$
 \|\delta(\Pi G)\|_{Z_0}\lesssim_B\sqrt T\,\|\delta V\|_Y . \tag{14}
$$
No free positive lower bound on the observation time entered (14).

### Pressure, deformation and slope

Here are details to keep the weak estimates uniform under pressure inversion. The ratio $\beta_{h,r}/\beta_{h+j,r}$ is at most $(1+|j|)^2$ by its formula. A strong slow multiplier therefore acts on $Z_0$, at cost controlled by its $X$ norm, absorbing the polynomial with the spare radius. This proves boundedness of $J,K,H^{-1}$ and the projection on $Z_0$ by the same series as before, after reducing the slope radius. For the following difference estimates all fixed factors of $S N\partial_\theta$ and $D^0 S$ are harmless.

For fixed $s$ use the auxiliary sum
$$
 |f|_{\rm aux}=\sum_{h,r} e^{(\rho-1/4)d}|f|_{h,r}/R^2.
$$
Strong slow multiplication and each inverse series act on this sum at the same time. Writing $Q=\nabla\Pi[(e_3-q)\cdot M]$, both $b$ of (4) and $S N\partial_\theta C$ are bounded in this sum uniformly in time. Indeed, the fast diffusion terms cost $O(r^2)$ on a velocity block, and $Q$ is bounded after a slow derivative with the spare radius. In the conservative form of $G$ the extra factor $r$ or horizontal derivative leaves a summable block cost since $\sum_r \sqrt R/R<\infty$ on dyadic blocks. The multiplier defining $A$ costs at most a slow derivative. Consequently, inserting one $\delta q$ in an outer projection or inverse costs at most $C_B\|\delta q\|_Y$ into $Z_0$. To see this directly, $\beta_{\rm out}\gtrsim R^2$ and $\delta q$ does not change $r$. Expand a difference of inverses as the product of the two inverses with one difference of their arguments between them. Use the auxiliary sum before that insertion and $Z_0$ after it.

The slope equation itself has
$$
 \|\delta Q\|_{Z_0}\le C_B T(\|\delta V\|_Y+\|\delta q\|_Y).
$$
Indeed its output derivative costs $d/b_d\lesssim T$. In the product $(\delta Q)V$ use the same estimate with the strong velocity acting on $Z_0$ restricted to a slow input. The ratio from a slow source block to the new denominator is at most $(1+|h_V|)^2$ and all velocity blocks sum in the strong norm. Also $Q\,\delta V$ costs $C_BT\|\delta V\|_Y$ by the lower bound on $\beta$ and the spare radius on $Q$.

Every difference of the diffusion or commutator terms in (4) is a finite product with two derivatives divided by $N^2$ on nonzero blocks, possibly with slow interposed cut multipliers. The product costs at most $C r^2$ times the slow convolution of the absolute inputs. For a velocity difference at least one small slope remains. For a slope difference the other factors are bounded. Division by $\beta$ thus gives $C a\|\delta V\|_Y+C_B\|\delta q\|_Y$, with $a$ the slope radius. This reasoning includes the commutator with the outer $\partial_\theta S$ factor. Combining with (14), the forcing difference for velocity costs at most
$$
 (C_B\sqrt T+C_B a)\|\delta V\|_Y+C_B\|\delta q\|_Y.
$$
Apply (12) first to the slope, absorbing its own difference for small $T$, and then to the velocity. Choose $a$ and $T$ small enough depending only on $B$. The initial impulse at $s=0$ now proves (13).

## Output and observation schedule

Let $\|f\|_{\mathcal A_\alpha}=\sum_h e^{\alpha |h|}|\widehat f_h|$ for slow fields. For the mean, (5) and contraction of its heat factor give
$$
 \sup_t\|\delta M(t)\|_{\mathcal A_{1/2}}
 \le \|\delta M(0)\|_{\mathcal A_{1/2}}+ C_B\|\delta V\|_Y . \tag{15}
$$
Use Cauchy–Schwarz in $\theta$ for the average of a product, and $\eta\ge1$ to pay for the slow derivative. Without the derivative the same argument gives
$\int_0^T\|\delta\overline{V\otimes V}\|_{\mathcal A_{1/2}}\,dt\le C_B\|\delta V\|_Y$.

For a budget parameter $P\ge1$, omit $h$ when $P e^{-|h|/4}<1$ and otherwise retain $|n|\le \lfloor P e^{-|h|/4}\rfloor$. Take both members of conjugate pairs. The number of real scalar Fourier readings is at most $C_0P$ since $\sum_{h\in\mathbb Z^3}e^{-|h|/4}<\infty$. For omitted fast coefficients on retained slow modes $r\gtrsim P e^{-|h|/4}$, even for a partially retained block. On omitted slow modes $e^{-|h|/2}<P^{-2}$. Thus (1), (13) and (15) bound both output differences by $C_B P^{-2}$, including the omitted part of $M(0)$. Set $P=D/C_0$ for sufficiently large $D$.

### A finite rule from moments

In (4) use the observed initial projection multiplied by a complex scalar $z$. Expand at $z=0$ through degree $J$. The linear term is the heat evolution for $V$ and the time integral of the gradient of its mean vertical component for the slope, namely $q_{1,t}=\nabla\Pi (e_3\cdot M_1)$. At every higher degree the velocity forcing uses only previous degrees, after which that degree of $q$ is determined. Indeed every velocity nonlinearity contains at least two positive-degree factors. Inverse factors expand by a geometric series about $H=-I$. At each degree only finitely many fast frequencies occur, and the slow index is cut. Coefficients are computable by sums, products and time integrations of exponentials times polynomials. They are homogeneous polynomials of that degree in the measured data. No unknown future stress is an input.

The complex estimates on $|z|\le2$ and Cauchy's formula bound the omitted tail by $C_B 2^{-J}$ for the mean, the fast-averaged second product and low modal energies. For real fields, form energies with opposite Fourier indices and the bilinear dot product before expanding. Expand the whole observable through $J=\lceil 2\log_2 D\rceil+2$, so exact joint moments only through that degree are needed. Cost in number of moments, sampling error and arithmetic complexity are outside this information bound.

### Returning to physical observables

By [physical comparison](physical.md) the expected energies of modes $|j|\le N/16$ are recoverable uniformly on $[0,T]$ with sum of absolute errors at most $C_B(D^{-2}+e^{-c_BN})$. Use (15), the weighted Fourier algebra bound on the mean and the product difference identity. This controls correlations of the velocity projected onto these modes as well. By the modewise balance, with $E_j=|\widehat u_j|^2/2$, the cumulative nonlinear input is
$$
 E_j(t)-E_j(0)+2\nu |j|^2\int_0^t E_j(s)\,ds .
$$
This identity holds for each physical weak solution by testing a fixed Fourier mode. Since $\nu|j|^2$ is bounded on the output set, the same accuracy holds simultaneously for sums over **all balls within that band**. For a different, fixed-precision statement extending through fast bands, see [Section 8](spectrum.md).

The low spatial Fourier coefficients of $\mathbb E[u\otimes u]$ have the same error in time-integrated sum norm, using the bound after (15). For homogeneous laws the mean is spatially constant and conserved, so subtracting its tensor square gives the actual centered stress, with the same estimate. For general laws the low coefficients of $(\mathbb Eu)\otimes(\mathbb Eu)$ may contain products of high modes. They require separate consideration in [Section 6](centering.md).
