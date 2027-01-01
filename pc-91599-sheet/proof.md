# Force relaxation near a cancelled wrinkle mode

## 1. What can be seen at a late time

The answer to PC-91599 is **no**. The fixed-release exclusion of $5/2$ is due to 曹皓玮 (gitchw) [3], using the spectral analysis of Zhang and Cui [2]. Here we determine how the two allowed limits are connected at late, finite times, including sharp extremal corrections. The simultaneous limit in which the data approach a cancellation is essential for the lower envelope.

Use precisely the positive-frequency band $K=[1/2,2]$ and the equations of [1,2] (see [5] for physical background). Fix $0<\mu\le1/10$, put $L=(k-k^{-1})^2$, $p=P-2$, and write $\langle\cdot\rangle$ for integration in $dk$. The real displacement $u=ka$ on this band obeys
$$
 u_{tt}+2\mu k^2 u_t+k^3(L-p)u=0,\qquad
 \langle u^2\rangle=1,\qquad (u,u_t)|_{t=0}=(g,0),
$$
where $g$ is smooth, strictly positive on the closed band and normalized. The observable is
$$
 S_g(t)=tp(t)/\mu,\qquad
 p=\frac{\langle k^3Lu^2+2\mu k^2u u_t-u_t^2\rangle}{\langle k^3u^2\rangle}.
$$

**Theorem.** Let $\mathcal C$ be any nonempty family of admissible releases compact in $C^3(K)$. Set $\nu=\mu/8$. There are continuous real functions $a_0,a_1$ on $\mathcal C$ with no common zero, specified in Section 3. Uniformly on the family,
$$
 S_g(t)=\frac12+
 \frac{\nu a_1^2}{t a_0^2+\nu a_1^2}
 +O\left(\frac{\log t}{\sqrt t}\right). \tag{1}
$$
The exceptional releases have $a_0=0$. All others are called ordinary. For **each fixed** admissible release, with $\ell_g=3/2$ in the exceptional case and $1/2$ otherwise,
$$
 S_g(t)=\ell_g+\nu\ell_g^3\frac{\log^2t}{t}
                 +O_g\left(\frac{\log t}{t}\right). \tag{2}
$$
In particular both classes approach their respective limits from above at sufficiently late times. No monotonicity is asserted.

For the whole compact family,
$$
 \begin{aligned}
 \sup_{g\in\mathcal C} S_g(t)&\le
  \frac32+\frac{27\mu}{64}\frac{\log^2t}{t}
          +O\left(\frac{\log t}{t}\right),\\
 \inf_{g\in\mathcal C} S_g(t)&\ge
  \frac12-\left(\frac{\mu}{64}+o(1)\right)\frac{\log^2t}{t}. \tag{3}
 \end{aligned}
$$
There is equality to the displayed orders in the upper line whenever the family contains an exceptional release. There is equality to the displayed orders in **both** lines whenever the family contains a continuous path between ordinary releases with opposite eventual signs of $u(1,t)$. Such paths exist for all sufficiently small fixed positive $\mu$ by [4], as explained below. Thus even the sign of the first correction to the lower limit depends on whether the release is fixed or optimized.

The result concerns the continuum. We give no claim uniform as $\mu\downarrow0$ or over the entire noncompact class of smooth positive profiles.

## 2. Previous inputs and a uniform slow branch

For clarity, the following fixed-data facts are used from [2, §§1–5] and [3, §§2–6].

1. Global motion preserves the constraint. The energy
$E=\langle k^{-3}u_t^2+Lu^2\rangle$ decreases to zero, $E'=-4\mu\langle k^{-1}u_t^2\rangle$, and $p\to0$.
2. Near $k=1$, transforming $u/g$ by $e^{\mu k^2 t}$ gives two independent branches, one growing and one decreasing at exponential rates. The coefficient of the growing branch is analytic in $k$. If it vanishes at one, the zero is simple. Specifically [3] proves that for a decaying central solution $y=e^{\mu t}u(1,t)/g(1)$ one has $\int y'^2>(67/200)\mu^2\int y^2$. The boundary derivative at cancellation in [3, Eq. (8)] is $\mu^2\int y^2-3\int y'^2-\mu$, so it cannot vanish. All time integrals here run from zero to infinity.
3. The fixed-data limit is the order of that coefficient at one plus $1/2$. This already proves the required negative answer. The estimate excluding a double zero is an input to our extension.

Here is a uniform version of the bounds we need, to avoid assuming that a fixed-profile asymptotic can be optimized. At each finite time the solution depends continuously on $g$ by the pressure quotient, with denominator bounded below by $1/8$, and continuous dependence for the equation in the space of continuous functions. Thus $E(t)\to0$ uniformly by monotonicity and compactness, first along integer times. The quotient gives uniform $p\to0$ as well.

Use a fixed small closed neighborhood $J$ of one and write
$$
 \gamma=(\mu^2 k^4-k^3 L)^{1/2},\quad
 \rho=\gamma-\mu k^2,\qquad \alpha=k^3/(2\gamma).
$$
Take the positive root on $J$ and a complex neighborhood with $\operatorname{Re}\gamma\ge c>0$. At a common large $T$, choose the transformed growing solution equal to one at $T$, with logarithmic derivative $\gamma+w$,
$$
 w(t,k)=\int_T^t e^{-2\gamma(t-s)}
                   [k^3p(s)-w(s,k)^2]\,ds .
$$
The decreasing solution is normalized to one at $T$ with logarithmic derivative $-\gamma+w_-$, using minus the backward integral from $t$ to infinity with kernel $e^{-2\gamma(s-t)}$. Both are contractions on the same sufficiently small sup norm ball by increasing $T$. They vary continuously with the profile, since $p$ does so in the uniform norm on the tail by finite-time continuity and uniform convergence. They are holomorphic in $k$ by iteration and independent by their separated logarithmic derivatives at $T$. Denote the coefficient of the first solution in $e^{\mu k^2 t}u/g$ by $C(k)$, determined at $T$ from the linear initial-value solution with normalized initial data. This coefficient has the same order at one as in [2,3], since the decaying line is unique and changing the growing basis multiplies the coefficient by an analytic unit.

With $H(t)=\int_T^t p(s)\,ds$, integration gives the growing contribution to $u$ on $J$ exactly as
$$
 g C\,\exp\left\{-\gamma T+\rho t+\alpha H
       -\frac{w(t,k)+\int_T^t w(s,k)^2\,ds}{2\gamma}\right\}. \tag{4}
$$
The rest on $J$ and the full solution outside $J$, including first time derivatives, are uniformly exponentially small. For the latter statement the limiting two-by-two matrices off the interior of $J$ have strictly negative spectral abscissas. Each stable matrix has an exponentially decreasing semigroup bound that persists, with smaller exponent, under sufficiently small time-dependent perturbations by variation of constants. Use a finite cover of this compact set and the common small tail of $p$.

### Uniform integral estimate

For a possibly smaller $J$ we have $\rho\le-c_1(k-1)^2$. Integrating the energy identity and the identity from multiplying the equation by $k^{-3}u$ gives
$$
 H=\int_T^t E(s)\,ds+O(1),\qquad
 p^2\le C_1(E^2+\|u_t\|_2^2).
$$
Indeed $p=E-2\langle k^{-3}u_t^2\rangle+
\partial_t\langle k^{-3}u u_t+\mu k^{-1}u^2\rangle$ and the last primitive is bounded. Young's convolution inequality and absorption of $\sup |w|$ times the $L^2$ norm give
$\int_T^t\sup_k|w|^2\le C_2\int_T^t p^2$ on the complex neighborhood. Since $\int_T^t E^2\le E(T)\int_T^t E$ and $\alpha$ is strictly positive on $J$, we can take $T$ large enough that the real exponent in (4) is bounded below by $\rho t+c_2\int_T^t E-O(1)$ on $J$. The smallness needed for absorption depends only on the band and viscosity.

There is a uniform positive lower bound on $|C(1)|^2+|C'(1)|^2$ by compactness and simplicity, where the prime here differentiates in $k$. On $|k-1|\le1/\sqrt t$ the squared integral of $C$ is at least $c_3 t^{-3/2}$ for large $t$. For its affine part this follows by symmetry and the lower bound, and the quadratic remainder has norm $O(t^{-5/4})$. Since $g$ is uniformly positive, normalization forces $\int_T^t E=O(\log t)$. Consequently $H=O(\log t)$, $E=O(\log(t)/t)$ and $\int_T^\infty \sup_k |w|^2<\infty$ with a uniform bound. The tails tend uniformly to zero by the same convolution estimate starting at a late time, retaining the initial transient $w$ there. Indeed $w$ tends uniformly to zero by contraction and $p\to0$, and $\int_t^\infty p^2$ tends uniformly to zero by dissipation and the bound on $E$.

## 3. A two-term profile through the cancellation

Define
$$
 f(k)=g(k)C(k)\exp\left(-\gamma T-\frac1{2\gamma}\int_T^\infty w(s,k)^2\,ds\right),
 \qquad (a_0,a_1)=(f(1),f'(1)).
$$
Use one common $T$ and the same normalizations throughout. Shrinking $J$ if necessary, uniform convergence in a complex neighborhood and the Cauchy estimates give continuity of $f$ in $C^3(J)$ with respect to the data. Only the factor multiplying $g$ needs to be holomorphic. In particular, $a_0^2+a_1^2$ is bounded below by a positive constant. Put
$$
 x=k-1,\quad \delta=\sqrt{\nu/t},\quad z=x/\delta,\qquad
 D=a_0^2+\delta^2a_1^2,\quad A=a_0/\sqrt D,\quad B=\delta a_1/\sqrt D.
$$
Here $D\gtrsim t^{-1}$, $A^2+B^2=1$. Two local expansions matter,
$$
 \rho=-2x^2/\mu+O(x^4),\qquad
 \alpha=(1+x)/(2\mu)+O(x^2).
$$
In particular there is no cubic term in the decay exponent, since $kL=4x^2+x^4/k$.

In the variable $z$, divide $u^2\,dk$ by
$Z=e^{H/\mu}\delta\sqrt{2\pi}D$. Up to an error tending uniformly to zero in $L^1$ with any fixed polynomial weight, its density is
$$
 \phi(z)(A+Bz)^2,\qquad \phi(z)=e^{-z^2/2}/\sqrt{2\pi}.
$$
Indeed the multiplicative correction in (4) after extracting $f$ tends uniformly to one. Taylor's formula gives $f/\sqrt D=A+Bz+O(t^{-1/2}z^2)$. The leading exponent after division is $-z^2/2$ on bounded sets, and the densities of the growing contributions are dominated by a fixed polynomial times $e^{-c z^2}$, by $\rho\le-c_1x^2$ and $|(\alpha-\alpha(1))H|\le C|x|\log t$. Exponentially small remainders still vanish since $Z^{-1}$ grows at most polynomially. The approximate density has integral one. It follows that
$$
 H/\mu=-\log(\delta\sqrt{2\pi}D)+o(1),\qquad
 \|x^j u\|_2=O(t^{-j/2})\quad (j=0,1,\ldots). \tag{5}
$$

We now improve the error in the exponent. The pressure quotient and $\langle uu_t\rangle=0$ give, with $v=\|u_t\|_2$,
$$
 |p|\le C(t^{-1}+t^{-1/2}v+v^2),\qquad
 v'\le-(\mu/2)v+C(|p|+t^{-1}).
$$
The second follows from the evolution and $\|Lu\|_2=O(t^{-1})$ and holds for upper right derivatives. Since $v\to0$ uniformly, absorption and integration give $v+|p|=O(t^{-1})$. In the convolution for $w$ use $|w|^2\le\epsilon|w|$ on the common tail. Iteration replaces the exponential decay rate $2c$ in its majorant by $2c-\epsilon$, hence $w=O(t^{-1})$ there, also for its first $k$ derivative on $J$ by the Cauchy estimate. The exponential correction left in (4) has logarithm
$(\int_t^\infty w^2-w(t,k))/(2\gamma)=O(t^{-1})$.

## 4. The pressure expansion

Set $h=\delta H/\mu$, $C_t=\delta^2 f''(1)/(2\sqrt D)$ and
$\mathcal R=|AB|/\sqrt t+(\log t)/t$. To accuracy $O((\log t)/t)$ in the same weighted norms, the density after division by $Z$ is
$$
 \phi(z)(A+Bz+C_t z^2)^2(1+hz+h^2z^2/2). \tag{6}
$$
For $|z|\le\log t$ the omitted Taylor remainder in $f/\sqrt D$ is $O(|z|^3/t)$, and the error in the exponent after $-z^2/2+hz$ is $O((1+z^4+z^2\log t)/t)$. The next exponential Taylor error is $O(|h z|^3)$. Integrate against the Gaussian times a fixed polynomial and use the preceding Gaussian bound outside this range. This proves (6).

By the joint lower bound on the coefficients, $C_t=O(|B|/\sqrt t+1/t)$, separating $|a_1|$ bounded below from $|a_0|$ bounded below. The odd moments of the normalized density are therefore $O(|AB|+(\log t)/\sqrt t)$. In every even moment including the normalizing integral one may discard $C_t$ at cost $O(\mathcal R)$, since the linear cross terms only contribute through $O(|A C_t|+|B C_t h|)$.

We claim
$$
 S_g(t)=\tfrac12\langle z^2 u^2\rangle+O(\mathcal R).
$$
The denominator of the pressure is $1+O(\mathcal R)$ by the odd moment estimate. In $t k^3 L/\mu$ the quadratic part gives $z^2/2$, the cubic has coefficient $O(t^{-1/2})$ in $z$, and the higher remainder is $O(z^4/t)$. Also $t v^2=O(1/t)$. For the damping term use $k^2-1$ in place of $k^2$. On $J$, the logarithmic derivative of the growing basis before the transform is $\rho+w$, so
$$
 t u_t=\big(-z^2/4+t w(t,1)+O(|x|+z^4/t)\big)u+O(e^{-c' t}).
$$
The linear part of $k^2-1$ against the leading even polynomial again costs $O(\mathcal R)$ by the odd moment estimate. All other terms cost $O(1/t)$. This proves the claim without differentiating an asymptotic in time.

Write $M_j=\int z^j(A+Bz)^2\phi(z)\,dz$. Then $M_0=1$,
$M_1=2AB$, $M_2=1+2B^2$, $M_3=6AB$, $M_4=3+12B^2$. Expanding
$(M_2+hM_3+h^2M_4/2)/(2+2hM_1+h^2M_2)$ gives
$$
 S_g(t)=\tfrac12+B^2+2A^3 B h+
 \left(\tfrac12+2B^2-B^4-4A^4B^2\right)h^2+O(\mathcal R). \tag{7}
$$
Thus (1) holds, and for $t a_0^2/(\nu a_1^2)\to q$ the limit is $1/2+1/(1+q)$ with the evident convention at infinity. For a fixed ordinary release $B=O_g(t^{-1/2})$ and $H/\mu=(\log t)/2+O_g(1)$. For an exceptional one $A=0$ and $H/\mu=3(\log t)/2+O_g(1)$. This proves (2).

## 5. Sharpness under optimization

The quadratic coefficient in (7) is at most $3/2$ since $2B^2-B^4\le1$. In the upper estimate the deficit $A^2$ from $3/2$ absorbs the linear term for large $t$ and the error $O(|AB|/\sqrt t)$ up to $O(1/t)$. Now (5) gives $H/\mu\le(3/2)\log t+O(1)$, proving the upper line of (3).

For the other direction we need only consider $S_g(t)\le1/2$. Equation (7) then forces $|B|=O((\log t)/\sqrt t)$ by the quadratic inequality in $|B|$. Thus $a_1^2\le C D\log^2 t$ and $D\gtrsim1/\log^2 t$. In particular $H/\mu=(\log t)/2+O(\log\log t)$ by (5). In this region (7) becomes
$$
 S_g(t)=\tfrac12+(B+A h)^2-h^2/2+o(\log^2(t)/t),
$$
proving the lower line of (3).

At ordinary endpoints the sign of $a_0$ is precisely the eventual sign at one by (4). On the specified path both $a_0$ and, for each large $t$, $a_0+2a_1/\log t$ have a zero by continuity. The first supplies the upper equality by (2). At a zero of the second, $|a_1|$ is bounded below, $D\asymp1/\log^2 t$ and $B=-A\delta(\log t)/2$. The completed square is then negligible on the displayed scale, giving lower equality. In particular the lower envelope can fall below $1/2$ even though every fixed ordinary release eventually lies above it. The path hypothesis follows for some families by taking ordinary profiles with zero and one temporal sign changes from [4] and normalizing their linear interpolation in $L^2$. All profiles stay admissible. No time-dependent choice of profile is needed for the original question.

## References

1. [PC-91599](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91599), [proposal 15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800).
2. X. Zhang and Z. Cui, [proposers' analysis](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md).
3. 曹皓玮 (gitchw), [15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973), [simple-zero estimate and fixed limits](https://github.com/gitchw/physics-commons-contributions/blob/9734317646d0e34c93fc9709a45b88095133bf95/pc91599/proof.md).
4. Yohtaro Soga, [16020](https://github.com/OpenRSI-Foundation/physics-commons/issues/16020), [energy and temporal sign changes](https://github.com/gawakkyu0603-bit/physics/blob/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91599/proof.md).
5. Netherwood et al., [arXiv:2510.26529](https://arxiv.org/abs/2510.26529), physical context. The exact hypotheses here are those of [1].
