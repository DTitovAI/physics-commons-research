# A fixed pair of spatially mixing laws with a persistent prediction gap at shrinking scales

Working proof for PC‑714 · 12 December 2026 · Denis Titov (DTitovAI), Independent researcher · Developed with OpenAI Codex · Local research draft

## 1. Quantifiers and observable

Use unforced Navier–Stokes on $\mathbb R^3$ in the projected bounded mild convention of [the local comparison lemma](zoom.md). Let $h=1/3$. Use the real smooth radial filter $\phi$ of [the cutoff result](moving-cut.md), its Euclidean convolution kernel $G$ and $G_q(z)=q^3G(qz)$. With Fourier convention $e^{ik\cdot x}$, the kernel has transform $\phi(k)$ at unit scale. Write $\delta_z u=u(x+z)-u(x)$. For homogeneous solutions define
$$
 \begin{split}
 E_q(t)&=\tfrac12\mathbb E[u(t,x)\cdot(G_q*u)(t,x)],\\
 J_q(t)&=\mathbb E[\nabla(G_q*u)(t,x):u(t,x)^{\otimes2}]\\
 &=-\tfrac14\int\nabla G_q(z)\cdot\mathbb E[\delta_z u(t)|\delta_z u(t)|^2]\,dz,\qquad
 I_q(t)=\int_0^t J_q(s)\,ds.
 \end{split}
$$
The second expression for $J_q$ follows by homogeneity and incompressibility exactly as in (17). At fixed $q$ all kernels needed here are integrable. $-J_q$ is the nonlinear flux out of the smooth low-pass band. For these homogeneous bounded solutions the spectral energy identity has this nonlinear term: differentiate the smooth low-pass covariance by the weak equation on positive times and use translation integration by parts. The pressure term drops out by the transverse low-frequency test, equivalently by the translation spectral projection. The increment formula itself suffices below.

**Proposed theorem.** For any fixed finite $m\ge3$ there are two fixed initial probability laws, an integer $Q>1$, and constants $\tau_0,c>0$, with these properties.

* Both laws are homogeneous and isotropic, with a finite common initial range of dependence, and are supported on solenoidal fields with $\|a\|_\infty+[a]_{1/3}\le1$. Their full joint initial velocity moment functions agree through order $m$, at all spatial separations. Their common second-order structure function satisfies
$$
 c_1|z|^{2/3}\le \mathbb E|\delta_z a|^2\le c_2|z|^{2/3}
$$
for every direction and every sufficiently small positive separation, for some fixed $c_1,c_2>0$.
* For every $j\ge1$ take $q_j=Q^j$, $\nu_j=q_j^{-4/3}$ and $t_j=\tau_0 q_j^{-2/3}=\tau_0\sqrt{\nu_j}$. The bounded mild flows for these viscosities exist uniquely through their respective observation times. They are spatially mixing, homogeneous and isotropic. With $+$ and $-$ denoting the two ensembles,
$$
 |J_{q_j}^+(t_j)-J_{q_j}^-(t_j)|\ge c,\qquad
 |I_{q_j}^+(t_j)-I_{q_j}^-(t_j)|\ge c\, t_j.
 \tag{23}
$$
The separation also holds, with a possibly smaller positive constant, for the two final energies in units of $t_j$ as shown in §5.

The laws and their dependence range are chosen once for the budget $m$. They do not change with $j$ or viscosity. Neither $c$ nor $Q$ is claimed to be practically favorable. The result concerns a sequence of shrinking times and growing cutoffs. It is not an assertion about flux at a fixed positive time or anomalous dissipation of total energy. The two-thirds comparison is a spatial second-moment statement, not a full characterization of a developed turbulent cascade. The lower-bound mechanism uses a specially prepared local shear and a separated hierarchy of scales.

## 2. A finite cell at viscosity one

We first find two probability measures on smooth $2\pi$-periodic initial velocities depending on a finite mark. Take the signs $s$, amplitudes $r$, even integer $L$ and signed functional $\Lambda$ in [the fast-cell construction](lower.md), §4. The same choice works for $m=3$ by taking $L=4$. Use the initial field
$$
 a^{\rm cell}=(r B n^{-h}\sin(ny),\ r B n^{-h}\sin(nx),\
     A\cos y+s C n^{-h}\sin y\sin(ny)\cos(nx))
$$
with fixed $A,B,C>0$ and an integer $n\ge8$ fixed below. It has zero spatial mean. Let $\rho\in[0,1]$ multiply the **entire** initial field. Each measure has the same initial moments through $m$, since the field is affine in $s,r$. Uniform translations and orthogonal transformations are permitted. At viscosity one this cell evolves by the same exact equations as in §4 of the fast-cell construction. Only the unit vertical harmonic contributes to $J_1$ and $E_1$ since $\phi$ vanishes by radius $5/4$ and nonzero fast frequencies are farther out.

For all sufficiently large fixed $n$, the difference of the expected cell inputs at small positive time $\tau$ is
$$
 \Delta J_{\rm cell}(\tau;\rho)=D_n\rho^{L+2}\tau^{L-1}+O_n(\tau^L),
 \qquad D_n\ne0 ,
 \tag{24}
$$
uniformly in $0\le\rho\le1$. We detail the coefficient because here viscosity is fixed and the marked cell is chosen only once.

Put $X=nx$, $Y=ny$ and $\zeta=1/n$. The horizontal amplitude at time $\tau$ is $\rho r B n^{-h} e^{-n^2\tau}$. Write the vertical components as
$$
 w_0=\rho A\operatorname{Re}(e^{iy}Z_0),\qquad
 w_1=\rho C n^{-h}\operatorname{Im}(e^{iy}Z_1),\qquad w=w_0+s w_1 .
$$
In the notation of (10), both $Z_i$ have generator $n^2\nabla_\zeta^2-\rho B n^{1-h} r e^{-n^2\tau}D_\zeta$ in physical cell time, with starts $1,G_*=\sin Y\cos X$ respectively. These are only the unit carrier and its shifted fast sidebands. In the part of $J_1$ odd in $s$ there is exactly one horizontal factor and one of each vertical component. The horizontal factor contributes $r$. A time derivative can add at most one power of $r$. Terms below order $L-1$ cancel in the difference. At order $L-1$ every derivative must use that additional power. Thus only pure transport contributes, even in the presence of viscosity. After removing
$$
 ABC\, n^{-2h}(B n^{1-h})^{L-1}\rho^{L+2}\,\Lambda[r^L]
$$
the coefficient is a polynomial in $\zeta$ independent of $n$ apart from this argument. Indeed each order-$k$ transported factor is $(-D_\zeta)^k/k!$ applied to its start after the amplitude and $r$ are removed. The shell projection extracts only the mean of each $Z_i$, the low derivative is just the carrier derivative, and the other pairings select zero total rapid frequency. Shifts by $\pm2$ of the carrier cannot alias. The two opposite signs give a factor two which cancels the $1/2$ of the carrier average.

At $\zeta=0$, transported $Z_0$ is constant and all transported coefficients of $Z_1$ have zero mean by incompressibility. The surviving coefficient after the indicated removal is
$$
 -\frac{(-1)^{L-1}}{(L-1)!}\langle F,D_*^L F\rangle,\qquad F=\sin X .
$$
It is nonzero by skew symmetry as proved in the fast-cell construction. Choose $n$ large enough by continuity and hold it fixed. Ordinary finite Taylor expansion has bounded remainder on the compact amplitude interval for this finite family of smooth starts. This proves (24). The cells are given a uniform independent phase in all three coordinates. Their expected input is then the spatial average used here, unchanged by a common rotation of coordinates and velocities because the filter is radial.

## 3. Geometry, marks and a common broad spectrum

For a simple fixed geometry take a stationary Poisson process of intensity one in $\mathbb R^3$. Keep centers having no other original center within three. Use a fixed smooth radial cutoff $\chi$ between zero and one, equal to one on radius $1/2$ and supported strictly within radius one. Thus its translates $\chi_i$ about the retained centers have disjoint supports separated by at least one. The random variable $\rho=\sum_i\chi_i(0)$ has $\mathbb E\rho^{L+2}>0$, since the event of one center inside radius $1/2$ and no others within radius four of the origin has positive probability. Simplicity of the geometry is useful here. The covered volume can be small.

Give each center independent marks across the scales $q_j=Q^j$, $j\ge1$, and across centers. On active scale $j$ the mark is the cell field of §2 with independent uniform spatial phase and independent Haar orthogonal frame. All active marks use the plus cell law in one ensemble, the minus law in the other. Denote a marked field in physical coordinates by $f_{ij}$ before dilation and a bounded vector potential by $P_{ij}$ with $\operatorname{curl}P_{ij}=f_{ij}$. Use the mean-zero periodic potential with coefficient $ik\times f_k/|k|^2$ on each nonzero frequency in physical coordinates, so the potential transforms axially under reflections. The potential is also affine in $s,r$. Let $x_i$ be the center. The active contribution to the initial velocity is
$$
 a_{\rm act}(x)=\sum_{i,j} q_j^{-1-h}\operatorname{curl}_x
       \big(\chi_i(x) P_{ij}(q_j(x-x_i))\big).
 \tag{25}
$$
All curls are total derivatives. Thus the principal part at scale $q_j$ is $q_j^{-h}\chi_i f_{ij}$ and the correction is smaller by one power of $q_j$.

To ensure a two-sided second-moment law even between active scales, add an independent family of marked waves given the geometry. At each retained center and every scale $l=2^k$, $k\ge0$, use a unit transverse plane cosine with independent uniform phase and independent uniformly rotated frame. Use its corresponding potential and the same formula as (25) with $l$ instead of $q_j$. Multiply the sum by a fixed small positive number $\eta$. Call this field $a_{\rm bg}$. It is common in distribution to the two models. Write the full start as $a=a_{\rm act}+a_{\rm bg}$. Choose $A,B,C$ small from the start, or scale the common cell amplitude down before choosing the time in §4, so that (25) and the added field together satisfy the bound in §1 for every $Q\ge2$ and every sufficiently small $\eta$. Indeed a term at scale $l$ costs $O(l^{-h})$ in speed and $O(l^{1-h})$ in gradient, uniformly over centers by separation. Summing the smaller of the speed and gradient increment estimates gives the $C^h$ bound. The series converge uniformly and are divergence free in distributions.

Each active mark contributes exactly matching joint moments through $m$ conditional on the geometry. Multiplication by the cutoff and taking the potential and curl are fixed linear operations on that mark. Independence and uniform convergence give exact matching of all initial tensors through $m$ for the entire fields. Rotation and translation invariance follow from the geometry and frame laws. The initial field in a set is determined within distance four of the set by the original marked Poisson process. Thus the range of dependence is at most eight, independently of $Q,\eta,j$. The bounded mild solution is a measurable translation-equivariant factor of the process, by local iteration and uniqueness. The process is mixing since functions of the process may be approximated in mean square by bounded-region functions. Its evolved factors are mixing as well, without an assertion of finite dependence at positive time.

Conditional on the centers every marked contribution has mean zero by its independent phase. Its variance of increments therefore adds without cross terms. On the event that $0,z$ are inside the same constant core, the dyadic background increment at scale $l$ has conditional mean square
$$
 \eta^2 l^{-2h}\left(1-\frac{\sin(l|z|)}{l|z|}\right).
$$
This is the phase average followed by the uniform direction average in three dimensions. For $|z|\le1/4$ the core event has probability bounded below by using a single isolated center within radius $1/4$. Choose $l$ with $1\le l|z|\le2$. The parenthesis is bounded below by a positive constant, proving the lower structure-function bound. The upper bound follows from the common $C^h$ bound. The background coefficient $\eta$ will be fixed strictly positive, though it may be small.

## 4. A moving observation point and the scale limit

Choose $\tau_0>0$ small enough for (20) with unit viscosity and the common seminorm bound, and small enough that (24) averaged over $\rho$ has a nonzero value at $\tau_0$ and a nonzero integral over $[0,\tau_0]$. The same holds with the positive weight $e^{-2(\tau_0-\tau)}$ in the integral. This is possible since $D_n\mathbb E\rho^{L+2}\ne0$. At physical viscosity $q^{-1-h}$ and time $s=\tau q^{h-1}$, $0\le\tau\le\tau_0$, (20) holds with the same left side $\tau^{(1+h)/2}$. Thus all required flows exist by the local comparison lemma.

We prove the following uniform approximation as $Q\to\infty$ and $\eta\to0$. At each active scale $q=q_j$, after zooming by $q$ at the observation point $x$ and subtracting a suitable constant velocity, the increments at the observation time are approximated on every compact set of rescaled displacements by those of the isolated cell of amplitude $\rho(x)=\sum_i\chi_i(x)$. The comparison uses a shifted phase. Its errors tend to zero uniformly in $j$, marks and $\tau$.

Let $b$ be the sum of all active scales strictly below $q$ and the background smoothed at scale $1/q$ by a fixed smooth unit-mass mollifier. The whole sum of slower active scales is taken without smoothing. It satisfies
$$
 \|b\|_\infty\le C,\qquad
 \|\nabla b\|_\infty\le C q^{1-h}(Q^{h-1}+\eta).
$$
The difference of the background from its smoothing has supremum at most $C\eta q^{-h}$. At terminal time $s=\tau q^{h-1}$ choose $c$ by
$$
 c=b(x-sc),\qquad x_0=x-sc.
$$
For sufficiently large $Q$ and small $\eta$, $s\|\nabla b\|_\infty<1/2$, so this is a unique bounded measurable choice by contraction. Crucially $c$ is independent of the mark at the active scale conditional on the geometry and all other marks. Subtracting the full local velocity instead could bias the phase average.

For $0\le r\le\tau_0$ define
$$
 U(r,y)=q^h\big[u(q^{h-1}r,x_0+q^{h-1}r c+y/q)-c\big].
$$
Galilean invariance and scaling give the bounded projected mild equation with viscosity one. At $r=\tau$ the physical base point is exactly $x$. The initial rescaled field has uniform $h$ seminorm. On each fixed radius $R$ it differs from a translated cell of amplitude $\rho(x)$ by at most
$$
 C_R\left(Q^{h-1}+\eta+Q^{-h}+q^{-1}+q^{h-1}\right).
 \tag{26}
$$
Indeed the slower field minus $c$ costs $C R(Q^{h-1}+\eta)$ after rescaling, the background remainder costs $C\eta$, and the faster active scales cost $C Q^{-h}$. In the current term of (25) the curl correction costs $C/q$, and the cutoff differs from its value at $x$ by $O(R/q+s)$ by bounded speed of the chosen translation. Since supports are separated there is at most one relevant center in this small neighborhood for large $Q$. If $x$ is outside all supports the same cutoff estimate compares with the zero cell. In the nonzero case the shifted cell is the corresponding marked wave evaluated at $y+q(x_0-x_i)$, including its original independent phase.

The translated, rotated cell starts with amplitudes in $[0,1]$ form a compact family in the local uniform topology with a common global bound. Estimate (26) and §2 of [the local comparison lemma](zoom.md) prove the asserted local approximation at the terminal time. This passage allows the drift and phase shift to vary with the terminal time. Only single-time statistics and their integrals are compared.


## 5. Rescaling the observables and choosing the parameters once

At the terminal time and fixed physical $x$ the change of variables $y=qz$ in the flux identity supplies a factor $q^{1-3h}=1$ multiplying the unit-kernel expression in the increments of $U$. These increments have the common bound $C|y|^h$ by (21). The bound against $|\nabla G(y)|$ is integrable on all space. Thus the compact-set comparison passes to the full flux uniformly in $j,\tau$. Conditional on the geometry and the background and nonactive marks, the shifted active phase remains uniform. Here “nonactive” in this conditioning means all scales other than the one currently tested. A radial kernel gives the same scalar result for every orthogonal frame. Consequently for either law,
$$
 \sup_{j\ge1,\ 0\le\tau\le\tau_0}
 \left|J_{q_j}(\tau q_j^{-2/3})-
   \mathbb E_\rho J_{\rm cell}(\tau;\rho)\right|\longrightarrow0
 \qquad(Q\to\infty,\ \eta\to0).
$$
Although the shifted field $U$ need not be homogeneous, this passage used homogeneity only for the original flux identity and the phase average for the comparison cell.

For the viscous term use $E_q'=J_q-\nu\,\mathcal D_q$ with
$$
 \mathcal D_q=\mathbb E[u(x)\cdot(-\Delta G_q*u)(x)]
           =\tfrac12\int\Delta G_q(z)\mathbb E|\delta_z u|^2\,dz .
$$
This identity follows by expanding the square. For completeness the energy relation follows on $s>0$ by taking the trace of the filtered two-point equation. The projected heat formula in the translation Hilbert space agrees with the transverse Fourier multiplier at nonzero frequency, by the absolutely integrable Oseen kernels and homogeneity. For the smoothed test, the projected nonlinearity paired with $H_q u$ equals its unprojected pairing. The equation can therefore also be tested after bounded spectral truncation. Passing to time zero is justified by uniform convergence of the mild flow to its uniformly continuous start and the integrable fixed-scale kernels.

Now $\nu_j q_j^{2-2h}=1$. The same displacement argument with $|\Delta G(y)||y|^{2h}$ gives convergence of $\nu_j\mathcal D_{q_j}$ to the analogous expected cell dissipation at viscosity one. For that cell the low filter sees just the unit shell, so its dissipation equals $2 E_{\rm cell}$. The cell increments used here are phase averaged. Since the initial second moments agree, the **difference** of final low-pass energies multiplied by $q_j^{2/3}$ tends uniformly in $j$ in the same parameter limit to
$$
 \mathbb E_\rho\int_0^{\tau_0} e^{-2(\tau_0-\tau)}
             \Delta J_{\rm cell}(\tau;\rho)\,d\tau .
$$
This is the difference of the cell energy equations with common initial filtered energy. There is no assertion that the rescaled absolute total energies converge. Similarly the difference of integrated inputs multiplied by $q_j^{2/3}$ is approximated uniformly by the unweighted integral of the cell difference.

All three limiting comparisons are with nonzero constants chosen in §4. Choose a single finite $Q$ and a single $\eta>0$ so the errors for the differences are smaller than half the respective absolute constants. Fix both laws permanently at those values. The three estimates now hold simultaneously for all $j$, proving (23) and the final energy conclusion. There is no interchange of $m$ and $j$ and no tuning of the marks after observing a trajectory.

For these two fixed laws any prediction based on their common initial moments through $m$, including the complete spatial functions, incurs an instantaneous error at least $c/2$ for one or the other law at every tested scale. In particular at least one fixed law fails along an infinite subsequence. This statement concerns expectation over the law and does not locate which realization carries the flux. The constants can deteriorate with $m$. Knowing the entire initial law, allowing the moment budget to grow, or using actual time histories are different experiments.


## 6. Strengthening for a prescribed sequence of forecasters

The same construction permits an independent choice of the plus or minus **law** at each active scale, using the same choice at all centers for that scale. Choose any deterministic sign sequence, then draw the independent marks as before. The entire initial data through $m$ are the same for all such sequences. The uniform errors in (26) and the local limit never required the other scales to have a particular sign law. The estimates of §5 therefore hold simultaneously for every sign sequence, with the sign at scale $j$ selecting its own reference value of the instantaneous flux. Choose the fixed $Q,\eta$ with the single-law approximation error at most one quarter of the distance between those two reference values.

In particular, for **any** sequence of real forecasts using the common data through $m$ and the known parameters, first evaluate the predictions on these data. At each index choose the sign of the more distant cell-average value. This defines one fixed initial probability law before running any dynamics. The absolute instantaneous error then exceeds or equals one quarter of the nonzero reference separation at **every** tested index. This is a worst-case statement in which the law may depend on the forecasting rule. It does not imply that a specified individual ensemble defeats a rule already supplied with that ensemble's full distribution.


## 7. Finite coefficient audit for a four-factor budget

For $m=L=4$ the coefficient in (24) admits a short check. Let $T$ be the formal transport variable and $z=1/n$. Apply the pure transport exponential $e^{-T D_z}$ to $1$ and $-iG_*$ and denote their **zero Fourier coefficients** by $a(T)$ and $b(T)$. Their Fourier arrays are real in these complex envelopes. One application of $D_z$ sends an array $u$ to
$$
 (D_z u)_{ij}=\frac{i}{2}(u_{i,j-1}-u_{i,j+1})
       +\frac{j+z}{2}(u_{i-1,j}-u_{i+1,j}).
$$
Here $i,j$ are **integer indices** in this array formula, with no imaginary unit multiplying either difference. The initial side array has entries $-j/4$ at $(i,j)=(\pm1,\pm1)$. Each step changes the parity of the sum of the two indices. Consequently the two means have only even terms. The needed coefficients are
$$
 a(0)=1,\quad b(0)=0,\qquad [T^2]a=-z^2/4,\quad [T^2]b=-z/8,\quad
 [T^4]b=z/96+z^3/64 .
$$
The unit cosine amplitude has energy one quarter of its square. For this top degree in $r$ the input is just the derivative of the pure transport energy, whose sign difference uses the cross product of these means. Substituting $T=\rho B n^{1-h}r\tau$ gives the polynomial after removal of the factors in §2:
$$
 \frac{4}{z}[T^4]\,(ab)=\frac1{24}+\frac{3z^2}{16}.
$$
Together with $\Lambda r^4=3/32$ this yields, for $n=8$ and $h=1/3$,
$$
 D_8=\frac{137}{2048}AB^4C .
$$
This is a leading short-time coefficient before averaging the cutoff amplitude. It is not a measured percentage of the flux or the universal constant in (23). [The finite Lean file](Scale.lean) checks the array algebra and the rational normalization. [The rational program](check_exact.py) also checks the coefficient by a separate sideband calculation and tests budgets through fourteen.

