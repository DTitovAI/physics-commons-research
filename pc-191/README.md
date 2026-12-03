# Identical spacelike constraints allow unbounded central Breit pressure

**Denis Titov · Physics Commons PC-191 · partial result · 3 December 2026**

For any finite choice of spacelike form-factor samples and derivatives, and any finite set of integrated moments below a threshold, there are mechanically stable stress profiles smooth at positive radius giving identical values of all these observations. Their central pressures grow without bound even as the form factors converge uniformly on the entire spacelike axis. One can also keep the low timelike discontinuity and any finite order of the ultraviolet expansion fixed. Finite spatial resolution changes the stability of this inverse problem.

## Convention and data

Use natural units. Let $t=Q^2\ge0$ denote the positive spacelike variable and let $F(t)=-D(-t)$ for the **total** proton energy–momentum tensor. Write $\widetilde D(r)$ for the inverse three-dimensional Fourier transform of $D(-q^2)$ with normalization $(2\pi)^{-3}$, and $M$ for the proton mass. The usual Breit-frame formulas are
$$p(r)=\frac{\widetilde D''+2\widetilde D'/r}{6M},\qquad
s(r)=-\frac{\widetilde D''-\widetilde D'/r}{4M}.$$
At zero this gives
$$p(0)=\frac1{12\pi^2 M}\int_0^\infty q^4F(q^2)\,dq
=\frac1{24\pi^2 M}\int_0^\infty t^{3/2}F(t)\,dt.$$
The sensitivity of this quantity to missing high-momentum information is established in the literature. The construction below describes how much can still be hidden under several simultaneous restrictions. [Polyakov and Schweitzer](https://arxiv.org/abs/1805.06596) · [Kumerički](https://www.nature.com/articles/s41586-019-1211-6) · [Shanahan and Detmold](https://arxiv.org/abs/1810.07589)

## Counterfamily with exact constraints

Fix any finite list of derivative evaluations $F^{(j)}(t_l)$ with $t_l\ge0$, and finitely many integrals $M_\beta(F)=\int_0^\infty t^\beta F(t)\,dt$ with $-1<\beta<3/2$. Fix any desired finite order $N$ of large-$t$ agreement and a scale $A>0$ above a chosen low timelike spectral interval. We can include $F(0)$ in the list, and include $M_0$ to preserve the mechanical mean-square radius $6F(0)/M_0$.

There is a reference $F_*$ and a family $F_R$ with identical values of every listed functional, $\|F_R-F_*\|_\infty\to0$ on $[0,\infty)$ and $p_R(0)\to+\infty$. Every individual pressure is finite at the origin. The functions are completely monotone on the spacelike axis and analytic off a negative real cut. They have identical timelike discontinuities below $A^2$, and for each member $F_R-F_*=O(t^{-k})$ for a chosen integer $k>\max(N,5/2)$. The large-$t$ constants can depend on $R$. Shear is nonnegative and normal stress is strictly positive at finite radius. These are example data vectors for every *choice of observations*. Extension to a particular measured data vector requires a compatible reference with the positive coefficient margin used below. Complete monotonicity is an explicit prior on this subclass.

**Building blocks.** For a smooth, nonnegative unit-integral density $\rho$ compactly supported inside $(1,2)$, put
$$\Psi_a(t)=\int_1^2\rho(u)\left(1+\frac{t}{a^2u}\right)^{-k}du.$$
These functions have norm one. Each has a continuous-band timelike cut within $[a^2,2a^2]$ in the timelike variable. Indeed, in the variable $v=a^2u$, integrate by parts $k-1$ times to express the kernel as the Cauchy transform of a smooth compactly supported density, with no boundary terms. Its spectral discontinuity may have either sign. Each contribution is completely monotone on $t\ge0$. A change of variables gives
$$M_\beta(\Psi_a)=a^{2\beta+2}\mathrm B(\beta+1,k-\beta-1)
\int_1^2u^{\beta+1}\rho(u)\,du.$$
This also holds at $\beta=3/2$. Thus each block contributes central pressure $c_k a^5$ with $c_k>0$. Its spacelike evaluations and finite derivatives stay bounded as $a\to\infty$.

**Reference and compensation.** Start with a positive completely monotone low-scale reference term $F_{\rm low}$ with a mass gap, finite central pressure and suitable asymptotics. A positive low-scale mixture of tripoles gives a $t^{-3}$ tail. An explicit log-enhanced option is
$$F_{\rm low}(t)=\int_{s_0}^\infty\frac{\log^2(s/s_0)}{(s+t)^4}\,ds,\qquad s_0>0.$$
It is a positive mixture of the same rational kernel type. After $s=tv$ the leading term is $t^{-3}\log^2(t/s_0)/3$. Such power–log behavior is motivated by perturbative analyses. Normalization and any reference tail shared by the members are inputs to the construction. [Tong, Ma and Yuan](https://arxiv.org/abs/2101.02395) · [Extended calculations](https://arxiv.org/abs/2203.13493)

Write $\Phi(a)$ for the finite vector of all listed observations of $\Psi_a$. Choose finitely many $a_i>A$ so their columns form a basis of $\mathrm{span}\{\Phi(a):a>A\}$. Fix weights $w_i>0$ and set $F_*=F_{\rm low}+\sum_iw_i\Psi_{a_i}$. Use at least one evaluation, for example $F(0)$, if the original list was empty. Choose
$$\max\bigl(\{0\}\cup\{2\beta+2:\ \beta\text{ is listed}\}\bigr)<\gamma<5,\qquad \epsilon_R=R^{-\gamma}.$$
Then $\epsilon_R\Phi(R)\to0$. Solve $\sum_i c_i(R)\Phi(a_i)=-\epsilon_R\Phi(R)$ in the fixed basis. All $c_i(R)$ tend to zero, so the coefficients $w_i+c_i(R)$ remain positive for large $R$. Adding $\epsilon_R\Psi_R$ to this corrected reference preserves the data exactly. The sup norm of the change is at most $\epsilon_R+\sum_i|c_i(R)|$, while the new high-scale term contributes $c_k R^{5-\gamma}$ to the pressure. The corrections on the fixed scales vanish. Each difference is a finite sum of order-$k$ kernels and all its cuts start above $A^2$. Taking $k>N$ gives the prescribed finite-order agreement. This proves the divergence without imposing a common scale of onset of asymptotic behavior.

**Stress conditions.** The positive mixtures have a Laplace representation $F(q^2)=\int e^{-h q^2}d\mu(h)$ with positive measure of mass $F(0)$. Their Fourier transforms have
$$\widetilde D(r)=-\int (4\pi h)^{-3/2}e^{-r^2/(4h)}d\mu(h).$$
Consequently $\widetilde D'/r$ is positive and decreasing for $r>0$, which implies $s\ge0$ and $p+2s/3=\widetilde D'/(2Mr)>0$. Integrating the Laplacian gives $\int_0^\infty r^2 p(r)dr= [r^2\widetilde D'(r)]_0^\infty/(6M)=0$. The endpoints vanish for these finite-pressure, mass-gapped kernels and the stated reference mixtures. The critical exponent $3/2$ is exact. Its moment is the central pressure up to normalization. A uniform higher moment $M_\beta$, $\beta>3/2$, bounds the contribution of $t>T$ to the critical moment by $T^{3/2-\beta}M_\beta$.

## What remains controlled at finite resolution

For a completely monotone $F$ with $F(0)=F_0$ decaying at infinity, take $h$ distributed as $d\mu/F_0$. At any $r>0$ put $y=r^2/(4h)$. Direct differentiation of the Gaussian gives
$$p(r)=\frac{F_0}{3M\pi^{3/2}r^5} E[g(y)],\qquad g(y)=y^{5/2}(3-2y)e^{-y}.$$
The minimum of $g$ is $g((5+\sqrt{10})/2)=-2.9334501\ldots$, and its maximum is $g((5-\sqrt{10})/2)=0.3752998\ldots$. These dimensionless bounds at fixed radius are sharp in the normalized completely monotone class, since a single Gaussian can realize either $y$. Equality in a subclass with fixed timelike spectrum or QCD asymptotics would require a separate argument.

For a Gaussian-resolution measurement, define $p_\sigma(0)$ by inserting $e^{-\sigma Q^2}$ in the central pressure integral, $\sigma>0$. If two nonnegative form factors are bounded above by $F_0$ everywhere and differ by at most $\delta$ up to $Q_{\max}$, put $x=\sigma Q_{\max}^2$. Splitting the integral gives
$$|\Delta p_\sigma(0)|\le
\frac{\delta\,\gamma(5/2,x)+F_0\,\Gamma(5/2,x)}
{24\pi^2M\sigma^{5/2}}.$$
Here $\gamma$ and $\Gamma$ are the lower and upper *unnormalized* incomplete gamma functions. With a global sup-norm error $\delta$ the bound becomes $\delta/(32\pi^{3/2}M\sigma^{5/2})$.

## Reproduction and scope

Run **python pressure.py** with NumPy and SciPy. Six rational constraints, including two values, a zero-transfer value and derivative, and two integrated moments, match exactly in the discrete-scale example. At $R=10^{12}$ its global sup-norm difference from the reference is bounded by $5.902\times10^{-5}$ while the central pressure is more than $112{,}779$ times its reference value. A separate continuous-band example rechecks the constraints with a different quadrature and verifies the pressure integral directly. The scales in these examples are dimensionless. The result supplies an obstruction and finite-resolution bounds for the total Breit stress. Extraction from scattering or lattice data and separation of the gluon contribution remain open. [Code](pressure.py) · [Output](checks.json) · [Research log](log.md)
