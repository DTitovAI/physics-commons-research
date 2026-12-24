# 2. Energy bounded on both sides, with full coarse momentum support

Take one of the bounded trials supplied by [section 1](1-trials.md) and the notation of [the theorem](proof.md). Two independent bounds are needed. A lower bound on a delayed loss removes the stationary atom, and a spatial estimate prevents the same loss from coming entirely from energies much smaller than $1/R$ in a superposition.

## 2.1. Uniform spatial upper bound

Fix a spatial axis. Write $\tau$ for unit translation along it, $\theta$ for reflection in its zero plane, $d=8R$, $s=\lfloor q/2\rfloor$. For a physical cylinder $F$ with support in the slab $[0,d]$ along that axis and arbitrary finite transverse extent, let $C(t)=\mathbb E\overline F\,\tau_t F$. For $t\ge d$ the site space with that axis as time gives
$$
 C(t)=\langle[\tau_d\theta F],T_i^{t-d}[F]\rangle_i
     =\int_{[0,1]}\lambda^{t-d}\,d\sigma(\lambda).
$$
Here $T_i$ transfers along the chosen axis. Each of the two vector norms is bounded by $\|F\|_2$ by ordinary Cauchy–Schwarz. The complex measure has total variation at most $\|F\|_2^2$ by Cauchy–Schwarz on spectral partitions. The formula follows by reflecting the first factor and shifting both factors by $d$. It uses no parity assumption on $F$. Translate the slab first if needed.

For $G=(1-\tau_s)F$, at every $k\ge1$ we have $kq-s\ge d$ and
$$
 \mathbb E\overline G\,\tau_{kq}G
 =2C(kq)-C(kq-s)-C(kq+s)
 =-\int\lambda^{kq-s-d}(1-\lambda^s)^2\,d\sigma .
$$
The absolute values sum over $k\ge1$ to at most $\|F\|_2^2$, since
$$
 0\le\lambda^{q-s-d}\frac{(1-\lambda^s)^2}{1-\lambda^q}\le1
 \qquad(0\le\lambda<1)
$$
and the atom at one contributes zero term by term. The negative lags are conjugate. At zero use $\|G\|_2^2\le4\|F\|_2^2$. The convolution estimate, or Cauchy–Schwarz on each diagonal of the Gram matrix, now gives
$$
 \left\|\sum_j v_j\tau_{jq}(1-\tau_s)F\right\|_2^2
 \le 6\|F\|_2^2\sum_j|v_j|^2 . \tag{6}
$$

For product arrays $c_z=v_{z_1}w_{z_2}u_{z_3}$ we can apply (6) on all three axes successively, since previous operations are transverse to the next slab. Use $\|f\|_2\le1$. For general arrays one more argument is essential. The spectral measure $\rho$ of $[h]$ for spatial translations by $q\mathbb Z^3$ has integral against any product of three squared moduli of univariate trigonometric polynomials bounded by $216$ times the Haar integral. Indeed, slice norms in the time Hilbert space equal ordinary probability norms. In particular convolution of $\rho$ with any translated product of three Fejér kernels is bounded by $216$, since these kernels are normalized squared moduli. Passing to the weak limit of the convolutions gives $\rho\le216\,dk$ with normalized Haar measure $dk$. This proves the upper bound in (A) for arbitrary arrays.

## 2.2. Two time lags and a lower bound

Expand $H_c$ into translates of $f$ with coefficients $a_y$. The eight offsets in each cell are distinct and
$$
 \sum_y |a_y|^2=8\sum_z|c_z|^2 .
$$
Different centers have separation at least $16R$ on some axis. Their translated boxes and one-link collars are disjoint for large $R$. For each translated tube $S_y$ let
$$
 r_y=f_y-\mathbb E(f_y\mid S_y^c).
$$
The conditional mean depends only on the exterior part of the trial and the boundary data of the affected faces by the Gibbs prescription. Hence $r_y$ is exterior to every other tube. The $r_y$ are mutually orthogonal in ordinary probability space, with squared norms $d_f$. They are orthogonal to every trial translated in time by $k=4R$, because those trials use no link in any tube. Consequently
$$
 \langle r_y,H_c(0)-H_c(k)\rangle_{L^2}=a_y d_f .
$$
Let $\omega_c$ be the time-energy spectral measure of $[H_c]$. For $\sum|c_z|^2=1$, Bessel's inequality and the **slice** correlation identity give
$$
 \int(1-e^{-4RE})\,d\omega_c
 =\tfrac12\mathbb E|H_c(0)-H_c(4R)|^2\ge 4d_* .
$$
By (1) and section 2.1,
$$
 \int(1-e^{-E})\,d\omega_c\le 8K/R,\qquad
 \int d\omega_c\le216 . \tag{7}
$$
Below $l/R$ the contribution to the delayed loss is at most $864l$. Above $U/R$ it is at most $16K/U$ when $R\ge U$, since $1-e^{-U/R}\ge U/(2R)$. Choose $l$ small and $U$ large to make each at most $d_*$, then increase $R_0$. What remains has mass at least $\eta=2d_*$. Homogeneity proves (A).

## 2.3. Consequences and limitations

The time spectral projection commutes with all spatial translations. Testing (A) on squared trigonometric polynomials sandwiches the coarse momentum measure of $P_R[h]$ between $\eta\,dk$ and $216\,dk$. For example, approximate the square root of each nonnegative continuous function uniformly. Multiplication by the square root of the density identifies its cyclic space with ordinary Haar $L^2$, intertwining translations. This proves infinite rank and the asserted regular representation. Coarse graining folds momenta. This estimate neither locates the original momentum in each fiber nor asserts normalizable states of exactly prescribed momentum.

Since the product of spatial differences has norm at most eight, the selected original probe satisfies
$$
                       \|P_R[f]\|^2\ge\eta/64 . \tag{8}
$$
The same is true after subtracting the constant mean. Take scales spaced by a fixed power of two larger than $U/l$ to obtain the disjoint intervals. Taking the largest dyadic $R\le\sqrt b$ gives $m\le2U/\sqrt b$.

The residual argument of [Yu, 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684) and the superposition estimate in [6476, section 5](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/5-band.md) previously gave a projection **down to zero with the atom removed**, $(0,U/R]$, in the latter SU(3) setting. Here the delayed loss, the bounded trials and (6) give a fixed positive lower endpoint in units of $1/R$ and also bound the coarse density above. This argument makes no claim about improved decay bounds for the fixed plaquette of [6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489).

[3. The action identity](3-action.md)
