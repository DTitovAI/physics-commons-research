# One initial spectrum, no exact finite moment order

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Companion theorem for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Research draft developed with OpenAI Codex.

## 1. Statement

**Theorem E.** In the class of [Theorem D](initial-data.md), fix *any* viscosity $0<\nu\le1$ and *any* time $0<t_*\le1/512$. There exist a common range of dependence, common deterministic bounds on every initial spatial derivative and a common initial two-point tensor with the following property.

For every finite $m$ there are two homogeneous, isotropic, spatially mixing, smooth-start ensembles satisfying all these same bounds. They have

* the same initial velocity joint moments of total order at most $m$, at **all** positions,
* identical even-order initial multipoint tensors at **every** order within each pair,
* the same complete initial single-position velocity distribution, even across different pairs.

Yet at $t_*$ they have different energy spectra, hence different two-point tensors. They also give different instantaneous nonlinear inputs at $t_*$ and different cumulative nonlinear inputs up to $t_*$. One fixed bounded smooth radial weight distinguishes all three scalar observables for every pair. Its precise definition is below. Initial dependence has finite range. The evolved laws are mixing, without a finite-range assertion at positive time.

These flows have unique bounded mild evolutions through the indicated time. The two initial laws in each pair differ. The gap can, and by Theorem D must, tend to zero with $m$. This result rules out **exact** determination in this class at one fixed finite order. It is consistent with controlled approximation to any positive tolerance using sufficiently many orders. It supplies no useful numerical lower bound on the gap for large $m$. It does not equate all joint distributions at up to $m$ points.

### Setup

Use angular frequencies and the scalar multiplier
$$
 W(k)=e^{-(|k|^2-1)^2}
 \left(\frac{\sin(\pi(|k|^2-1))}{\pi(|k|^2-1)}\right)^2 ,
$$
with removable values. Let $S=W(D)$ act on all components. This nonnegative Schwartz weight equals one on the unit sphere and zero at all other integer squared radii. It need not have compact spectral support. For a spatial average, ensemble expectation or whole-space integral according to the setting, define
$$
 E_W=\tfrac12\langle u,Su\rangle,\qquad
 J_W=\langle\nabla Su,u\otimes u\rangle,\qquad
 I_W(t)=\int_0^t J_W(s)\,ds .
$$
The differentiated index in $J_W$ contracts with the advecting velocity. Integration by parts and solenoidality identify it as the nonlinear **input** to the weight. The filtered energy balance is $E_W'=J_W-\nu\langle\nabla u,\nabla Su\rangle$. These are the same second-order and transfer observables controlled in Theorem D, with opposite sign to outward flux.

## 2. A periodic source of every odd coefficient

On the $2\pi$ torus start at $r w$, where
$$
 w(x,y,z)=(\cos z,\ \cos x-2\sin x\cos z,\ 0).
$$
This finite-mode field is divergence free and mean zero. The first component is $r e^{-\nu t}\cos z$, and the second is
$r e^{-\nu t}\operatorname{Re}[e^{ix}f(t,z)]$
where
$$
 f(0,z)=1+2i\cos z,\qquad
 \partial_t f=\nu\partial_{zz}f-i r e^{-\nu t}\cos z\, f .
$$
The pressure can be constant. By the cosine walks of [the edge calculation](moments.md) the vertical mean of $f$ is $H(r,t)+2K(r,t)$, where
$$
 H=\sum_{j\ge0}(-1)^j h_j(t) r^{2j},\qquad
 K=\sum_{j\ge0}(-1)^j k_j(t)r^{2j+1}.
$$
Here $h_0=1$ and all the other $h_j,k_j$ are positive and have strictly positive derivatives for $t>0$. Indeed after taking out the displayed phase signs, each return walk has positive heat weights and interaction factors $e^{-\nu s}/2$ on an ordered time simplex. There is at least one such walk at each indicated order. The last state is vertical frequency zero, so no vertical damping depends on the final time beyond the last interaction. Increasing the endpoint differentiates the simplex at its last face with a strictly positive integrand. Factorial time bounds justify the series.

The odd part in $r$ of $E_W$ is exactly $e^{-2\nu t}r^2 H K$, from the unit-frequency component of the second velocity. The coefficient of every $r^{2j+3}$ has sign $(-1)^j$ and is nonzero. Since the weight selects only unit frequencies on this lattice, $J_W=(\partial_t+2\nu)E_W$. Every indicated odd coefficient of $J_W$ has the same strict sign for every positive time, by the preceding derivative argument. So does its time integral.

## 3. A single compact packet with all those coefficients nonzero

Take a real periodic trigonometric vector potential $A$ with $\operatorname{curl} A=w$, obtained by Fourier inversion on the nonzero modes. Choose a nonnegative nonzero smooth function $\chi$ supported inside the unit ball. For $R>1$ put
$$
 w_R(x)=\operatorname{curl}_x(\chi(x/R) A(x)).
$$
Use whole-space integration for the three functionals on the solution starting at $r w_R$. For an odd integer $q\ge3$ and any of the three functionals, write $c_q(R)$ for its coefficient of $r^q$ at $t_*$. Write $\bar c_q$ for the corresponding periodic coefficient with normalized spatial average. We claim
$$
 R^{-3}c_q(R)\ \longrightarrow\ \bar c_q \int_{\mathbb R^3}\chi(x)^q\,dx,
 \qquad c_q(R)\text{ is real analytic for }R>1 .                       \tag{7}
$$

Here are details of the limit, including zero output frequencies where a bare pressure projection would cause trouble. The degree $j$ velocity coefficients from an initial $a$ obey
$$
 U_1=e^{\nu t\Delta}a,\qquad
 U_j=-\int_0^t e^{\nu(t-s)\Delta}\mathbb P\operatorname{div}
             \sum_{\ell=1}^{j-1}U_\ell\otimes U_{j-\ell}\,ds .
$$
These are the actual coefficients near scalar amplitude zero by the contraction of the mild equation. The coefficient integrals for a compact initial packet are finite. For example its Fourier transforms at each finite degree are rapidly decreasing in size by the finite convolution formulas, with possible loss of smoothness of the symbol at zero. They belong to $L^1\cap L^2$. The expansion at zero for quadratic integrals can also be taken in $L^\infty\cap L^2$ using the $L^1$ heat-kernel bounds in Theorem D and the product estimate.

Expanding the recursion gives finitely many multilinear integrals at each degree. At each internal frequency $p$ the factor $\mathbb P(p)\operatorname{div}_p$ is continuous with value zero at zero and norm bounded by $|p|$. All multipliers including the terminal weight, derivative and heat factors are continuous and of at most polynomial growth on the real frequency variables, uniformly on the bounded time simplices. With $\widehat g(\xi)=(2\pi)^{-3}\int e^{-i\xi\cdot x}g(x)\,dx$, every leaf is a finite sum of
$$
 R^3\,\widehat\chi(R(\xi-k))\, i\xi\times A_k
$$
over the original modes $k$. The final space integral imposes $\sum_i\xi_i=0$ and contributes $(2\pi)^3$. Change the first $q-1$ variables to $\xi_i=k_i+\eta_i/R$. After division by $R^3$ all scaling cancels. The last profile factor is $\widehat\chi(-R\sum k_i-\sum_{i<q}\eta_i)$. When the integer frequencies fail to sum to zero this tends to zero. Otherwise each symbol converges to its periodic one and the envelope integral is $\int\chi^q$ by Fourier inversion. The first $q-1$ Schwartz factors times a polynomial dominate the integrands, since the last frequency is fixed by the others. This proves the limit also for $I_W$.

For analyticity use a **different** change of variables $y=x/R$ in the entire problem. The initial field becomes $R^{-1}\operatorname{curl}_y(\chi(y)A(Ry))$, analytic in $R$ in every finite smooth norm on its fixed support. In the transformed coefficient formulas the projection is independent of $R$, each spatial derivative costs $R^{-1}$, the heat multiplier has parameter $\nu(t-s)/R^2$, the terminal weight is $W(\xi/R)$ and the volume factor is $R^3$. Extend the latter weight by substituting $(\xi\cdot\xi)/R^2$ for the squared norm. In a sufficiently small complex neighborhood of any positive real $R$ the real parts of $R^{-2}$ and $R^{-4}$ are positive. Quartic damping dominates any imaginary growth from the sine, uniformly there. Use bilinear Fourier pairings of opposite frequencies in this extension. The transformed leaf functions are uniformly rapidly decreasing there by integration by parts. Dominated holomorphic integration proves (7).

Each of these countably many real analytic functions is nonzero somewhere, by §2 and (7). Its zero set is discrete in the open interval. Choose a single $R\in(1,2)$ outside their union. This is an existence argument without a numerical choice of $R$. The use of analyticity permits a common finite radius even though the limit argument alone need not be uniform in order.

## 4. Placing the packets

Start with a unit-intensity homogeneous Poisson point process on $\mathbb R^3$. Keep a point only if no other original point lies within $3R$. The retained centers are separated by $3R$, have positive finite intensity $\lambda$ and their law is invariant under all Euclidean motions. For example, an isolated point occurs with positive probability by prescribing one point in a small ball and no others in a larger ball. The intensity measure is a constant multiple of volume by translation invariance. Give each center independent Haar $O(3)$ and scalar marks $O_j,Z_j$. Set
$$
 a(x)=s\sum_j Z_j O_j w_R(O_j^\top(x-X_j)),\qquad |Z_j|\le 1.
$$
The supports are disjoint. All initial spatial derivatives have common deterministic bounds. Choose $s_0>0$ sufficiently small that (1) holds with strict slack for $|s|\le 2s_0$. This is possible by the bounds on the first two derivatives and the velocity, using the Lipschitz and twice-supremum estimates for each gradient difference. One field restriction uses only the marked Poisson process within $4R$ of its set. The initial fields thus have finite dependence range $8R$. The deterministic solution map commutes with translations and orthogonal transformations under (2) of Theorem D. It is measurable by the mild iteration. The path law is a factor of a mixing law and hence mixing: pull back events and use approximation by bounded-region events of the independent-increments process. This argument does not require propagation at finite speed.

For each odd $q\ge3$ use two scalar mark densities
$$
 \frac{1\pm P_q(z)}2\,{\bf 1}_{[-1,1]}(z),
$$
where $P_q$ is the degree-$q$ Legendre polynomial with $P_q(1)=1$. For clarity, by Rodrigues' formula and integration by parts the integrals against powers below $q$ vanish and $\int_{-1}^1z^qP_q(z)\,dz>0$. Nonnegativity follows from $|P_q|\le1$ on $[-1,1]$, for instance by the representation
$P_q(\cos\theta)=\pi^{-1}\int_0^\pi(\cos\theta+i\sin\theta\cos\phi)^q d\phi$,
obtained by expanding the generating function. The laws are negatives of one another and the absolute value of the mark is uniform on $[0,1]$ for all $q$.

Conditional on the centers and orientations, every product of fewer than $q$ initial components has the same expectation under the two mark laws, even at different positions, by independence of marks. Their even-order tensors agree at every order by global sign reversal. Since $q\ge3$, the two-point tensor is also common across all $q$. At a fixed position at most one packet contributes. The distribution of the speed is therefore the same across all laws, and isotropy upgrades this to the complete vector distribution. This common initial covariance is smooth and compactly supported by the derivative bounds, finite dependence and zero mean. In particular it has a continuous spectral density, in contrast to a global random rotation of a periodic lattice.

## 5. Why the differences survive the ensemble average

For each sign let the scalar output be the ensemble expectation at the origin in the definitions of §1. It is real analytic in $s$ on $(-2s_0,2s_0)$. Indeed for real $s$ the velocity is uniformly bounded through $t_*$ by Theorem D. On short subintervals the original **unclipped** mild equation is a contraction on a ball in complex bounded fields around a real start, by the same integrable kernel estimate. A finite number of restarts depending only on $\nu,t_*$ and the common bound gives analytic dependence locally in $s$, with a neighborhood uniform over all samples. One may take the perturbation at each step small enough that the preceding Lipschitz amplification remains within the next ball. The uniform bound and integrable kernels of $S,\nabla S$ pass analyticity to the averaged products, using bilinear extensions. This argument applies for every fixed positive viscosity.

The coefficient of $s^q$ in the **difference** of the two expectations for any one of the three outputs is exactly
$$
 \lambda\, c_q(R)\int_{-1}^1z^qP_q(z)\,dz .                            \tag{8}
$$
To verify it, first retain only centers in a large deterministic ball after thinning. Each degree-$q$ term is multilinear in $q$ initial factors. For the difference of expectations a term using two or more centers vanishes: every mark in it occurs fewer than $q$ times. In the surviving terms all factors belong to a single center. Integrating the translated local coefficient over the center gives its whole-space integral, unchanged by the orientation because $W$ is radial. The expectation of the sum uses only the intensity measure, with no need for independence of the retained centers. For the infinite-volume limit the finite-degree velocity fields are uniformly bounded and converge locally at each time by induction, using the integrable projected heat kernel bound $12/\sqrt{\nu(t-s)}$. This also passes the local output products and time integrals. On the single-packet side the products are absolutely integrable by $L^2$ Cauchy–Schwarz and the fixed-degree supremum bounds. Translation integration and averaging over orientations are justified by these same bounds. This proves (8).

Hence for each $q$ the three analytic differences are nontrivial. Choose one $s\in(s_0/2,s_0)$ avoiding the countably many zeros, simultaneously for every $q$ and output. Given $m$, take an odd $q>\max(m,2)$. This proves Theorem E. The choices of $s,R$ may depend on $\nu,t_*$. For any prescribed countable list of positive viscosity/time pairs the same proof excludes countably many zeros twice and gives a single choice working throughout that list. Thus one may keep the initial length and velocity scales fixed along a sequence of arbitrarily large Reynolds numbers. No uniform lower bound on the gaps along that sequence is claimed.

In particular, the pair for a fixed finite moment order has nonzero transfer difference at a fixed positive time without appealing to singular-data branching. This uses the two-wave calculation of the earlier minimax work as a source of nonzero coefficients and the spatial packet construction as a way to enforce isotropy and mixing. The sign reversal by itself is familiar in the turbulence literature. The mark matching and common-parameter argument are needed for the all-orders quantifiers here.
