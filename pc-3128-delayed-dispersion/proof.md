# A rigidity test for backward dispersion, and an initial layer that evades it

Denis Titov (DTitovAI) · 12 December 2026 · PC‑3128 · Local mathematical draft with OpenAI Codex

## 1. Setup and scope

On the unit three-torus write $x=(x_1,y)$ with $y$ transverse and two-dimensional. Use a single smooth time-independent low-mode force $(f(y),0,0)$, for example $f(y)=\sin(2\pi y_2)$. For a sequence $\nu\downarrow0$ take deterministic shear data $(a_\nu(y),0,0)$, smooth for each viscosity, with no uniform derivative bound. These are exact forced Navier–Stokes solutions with constant pressure and longitudinal speed
$$
 U_\nu(r)=P_{\nu r}a_\nu+\int_0^r P_{\nu l} f\,dl,
 \qquad P_b=\exp(b\Delta_y).
$$
Here $P$ also denotes the corresponding heat semigroup after lifting to Euclidean space. At any prescribed $0\le s<t$ the backward law of a tracer with diffusivity $\nu/Sc$ is the law modulo one of
$$
 (x_1-D_\nu(y)+\sqrt{2\nu/Sc}\,W^1_{t-s},\ y+\sqrt{2\nu/Sc}\,W_{t-s}),
 \quad D_\nu(y)=\int_s^t U_\nu(r,y+\sqrt{2\nu/Sc}\,W_{t-r})\,dr .
$$
The two Brownian motions are standard, independent and of the appropriate dimensions. This follows by direct solution in backward elapsed time. The fixed force contributes $b(y)=(t^2-s^2)f(y)/2+o(1)$ to $D_\nu$, with the error tending to zero in mean uniformly in $y$ by the heat approximation and Brownian continuity. No randomization of the velocity or endpoints is used in defining a conditional law.

**Rigidity.** Suppose $\sup_\nu\|a_\nu\|_\infty\le M$ and $2M(t-s)<1$. If the torus laws converge weakly along a common sequence at every point of a measurable set of positive volume, then the limit is Dirac at almost every point of that set. The restriction on $M(t-s)$ can be omitted if convergence is observed on the longitudinal lift. One may remove any common smooth part of the initial shear before imposing the bound on the remainder. In particular arbitrarily thin, order-one oscillating shears need not be compact at time zero for the rigidity result.

## 2. Proof by blowing up at density points

Translating away the endpoint and the deterministic force shift reduces convergence to that of the longitudinal displacement due to $a_\nu$ alone. The transverse and longitudinal Brownian endpoints vanish in probability. That shear displacement lies in $[-M(t-s),M(t-s)]$, which injects continuously into the circle under the stated restriction. Compactness gives a continuous inverse on the image. Hence its mean
$$
 g_\nu(y)=\int_s^t P_{\nu d(r)}a_\nu(y)\,dr,\qquad
 d(r)=r+(t-r)/Sc
$$
converges on a transverse set of positive measure. More precisely the measurable set $E$ of convergence of these means contains almost all of the relevant transverse sections by Fubini. The same conclusion follows assuming convergence of the lifted laws, using the bounded shear displacement. We show that wherever the means converge the displacement concentrates, up to a null set.

Exhaust $E$ up to a null set by countably many compact subsets on which $g_\nu$ converges uniformly to a continuous function $g$, using Egorov, inner regularity and continuity of each $g_\nu$. Take a density point $y$ belonging to such a subset. Rescale by $l=\sqrt\nu$ and lift periodically. Along any subsequence extract a further subsequence of $A_\nu(z)=a_\nu(y+lz)$ converging weak-star in $L^\infty(\mathbb R^2)$ to $A$. This uses the bound and separability of $L^1$. Then
$$
 g_\nu(y+lz)\to\int_s^t P_{d(r)}A(z)\,dr
$$
locally uniformly. Indeed the Gaussian kernels and their translates on compact parameter sets are compact in $L^1$, and $\min d>0$. The complement of the good subset occupies a vanishing fraction of every rescaled ball by density. On the good subset the rescaled means converge uniformly to $g(y)$ on such balls. Thus the continuous limit equals that constant everywhere.

Convolution with the averaged heat kernel is injective on bounded functions. Its Fourier multiplier $\int_s^t\exp(-d(r)|\xi|^2)dr$ is strictly positive. For the difference $A-g(y)/(t-s)$ one divides each compactly supported smooth Fourier test by this multiplier on its support. The Fourier transform of the difference vanishes as a distribution, hence $A=g(y)/(t-s)$ almost everywhere. No bounded inverse on a normed data space is required.

For each $r>0$, $P_r A_\nu$ therefore converges on every bounded set to that constant along the extracted sequence. Use the same continuous Brownian path for the integral defining $D_\nu$ after rescaling. The displacement from the initial shear converges almost surely to $g(y)$ by domination by $M$. The single instant $r=0$ is harmless even if $s=0$. Every subsequence has this further subsequence, so convergence in probability to the deterministic value holds on the original sequence. This proves rigidity. For a common continuous initial shear uniform convergence follows directly for any finite time.

## 3. Why the common sequence matters

Consider one Fourier wave $a_\nu=A\sin(2\pi n y_1)$ at $s=0$, with $A>0$, $2At<1$, integer $n\to\infty$ and $\mu=\nu(2\pi n)^2\to\mu_*\in(0,\infty)$. At each fixed endpoint there are subsequences along which the phases $2\pi n y_1$ converge modulo $2\pi$. The displacement due to this wave then has the limit law
$$
 A\int_0^t e^{-\mu_* r}\sin(\alpha+\sqrt{2\mu_*/Sc}\,W_{t-r}^{(1)})\,dr,
$$
where $\alpha$ is that phase limit. The Brownian support on continuous paths starting at zero includes paths reaching two distinct sine plateaus arbitrarily quickly. The integral is continuous in the path and is nonconstant for every phase. Therefore every such cluster law is non-Dirac. Its variance has a positive minimum over the phases, by compactness and continuity. Yet no common subsequence gives convergent laws on a positive-volume set by §2. Averaging over the transverse coordinate or selecting an endpoint-dependent subsequence would hide this distinction.

## 4. A genuine common limit if initial energy is allowed to grow

Again set $s=0$, now with $\mu\to\infty$ and wave amplitude $A_\nu/\mu\to a$, $0<a<1/2$. For example, choose $\nu=1/n$ and $A_\nu=a\mu$. At every endpoint, uniformly in its initial phase, the limiting displacement is
$$
 b(y)+aZ,\qquad Z=\int_0^\infty e^{-v}\sin\Theta_v\,dv,
$$
where $\Theta$ is stationary circle Brownian motion of generator $Sc^{-1}\partial_\theta^2$. To see this put $v=\mu r$ and first retain $v\le R$. The phase at $v=R$ is circle heat from the endpoint for duration $\mu t-R$. Its total variation distance to uniform is at most $\sum_{k\ge1}e^{-k^2(\mu t-R)/Sc}$ by the Fourier series. From $R$ down to zero its evolution is homogeneous circle Brownian motion. The stationary motion is reversible. The omitted part is bounded by $(A_\nu/\mu)e^{-R}$, proving the result after letting $R$ grow. This convergence is of conditional laws, with the terminal location kept fixed.

Stationarity gives $\mathbb E\sin\Theta_v\sin\Theta_w=e^{-|v-w|/Sc}/2$ and hence
$$
 \operatorname{Var} Z
 =\tfrac12\int_0^\infty\int_0^\infty e^{-v-w-|v-w|/Sc}\,dv\,dw
 =\frac{Sc}{2(Sc+1)}.
$$
The variance is strictly positive and the support interval of $aZ$ has length below one, so the torus limit is non-Dirac. If $A_\nu=o(\mu)$ the deterministic bound $A_\nu/\mu$ forces collapse. For any fixed positive $s$ the large wave also disappears in the stated linear-amplitude regime, by the extra $e^{-\mu s}$.

The second construction has divergent initial energy and a viscosity-dependent initial datum. It is a diagnostic example, not a turbulent solution under a common smooth start. The rigidity theorem excludes a much broader class of bounded shears, still only shears. Neither statement establishes the positive milestone in the official Lean formulation.

## 5. Sources and boundaries

[Problem PC‑3128](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3128) specifies the common-sequence question. Its broader setting is discussed in [Easy turbulence](https://arxiv.org/abs/chao-dyn/9907024), [Particles and fields in fluid turbulence](https://arxiv.org/abs/cond-mat/0105199) and [Beyond chaos](https://arxiv.org/abs/2512.24469). [Drivas and Eyink](https://arxiv.org/abs/1606.00729) develop the relation of backward stochasticity to scalar dissipation. We use elementary conditional heat averaging for the shear, not an inference from averaged scalar dissipation. The distinction between fixed and varying initial data is essential.
