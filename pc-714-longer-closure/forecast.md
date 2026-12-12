# An order-four prediction and sharp time powers

Denis Titov (DTitovAI), independent researcher · PC-714 · 12 December 2026 · Developed with OpenAI Codex

## 1. Prediction experiment

Use arbitrary translation-invariant initial laws satisfying [Theorem 1](window.md), with $V^2=\mathbb E|a(0)|^2>0$ and $E_0=V^2/2$. The input of order $j$ consists of all initial velocity moment functions with at most $j$ factors at arbitrary positions. It does not consist of $j$ scalar readings. The viscosity and time are given.

For a fixed time $0<t\le1/8$ let the target be either the kinetic energy spectral measure $E(t)$ or the cumulative nonlinear input measure $I(t)$, in both cases restricted to $|k|\le1$. Use total variation error divided by $E_0$. Alternatively use the radial version or just the scalar band $1/2\le |k|\le1$. The minimax error $r_j$ is the infimum over prediction rules of the supremum over initial laws.

**Theorem 2.** For $0<\nu\le1/100$ the following bounds hold. The upper bounds also hold for $0<\nu\le1$.

| Order | Lower bound, either target | Upper bound, energy | Upper bound, cumulative input |
|---|---:|---:|---:|
| 2 | $0.229t$ | $2.11t$ | $(1+2\nu t)2.11t$ |
| 3 | $0.047t^2$ | $3.2t^2$ | $(1+2\nu t)3.2t^2$ |
| 4 | $0.0072t^3$ | $9.1t^3$ | $(1+2\nu t)9.1t^3$ |

These powers are sharp. The constants are bounds. They still hold when restricted to isotropic mixing laws of smooth starts with finite initial dependence range, which can vary with the law. At $t=1/8$, the order-four upper bound is below 1.79 percentage points of initial energy at $\nu\le0.01$, against a two-point lower bound of 2.8625 points. At $1/16$, one may use 6.1 in place of 9.1, giving a ratio of the order-two lower bound to the order-four upper bound above 9.5. The ratios concern guarantees at a specified time. They do not compare performance on every input.

## 2. Explicit predictions

Use the Hilbert norm $\|X\|^2=\mathbb E|X(0)|^2$ of jointly homogeneous fields. Denote the translation spectral resolution by $\Pi$ and the scalar cross-measure by $\mu_{X,Y}(B)=\sum_i\langle X_i,\Pi(B)Y_i\rangle$ on the complexification. The constructions are on the probability space of initial fields. Spatial translations are unitary and strongly continuous on the closed span of the mean-square continuous observables used here. Summing over disjoint sets and applying Cauchy–Schwarz gives $\|\mu_{X,Y}\|_{\rm TV}\le\|X\|\|Y\|$. Write $S_s=\exp(\nu s\Delta)$ and $\mathbb P$ for the transverse projector at each nonzero frequency. Its value at zero may be the identity.

For time-dependent tensor $F$ put
$$
 D(F)(t)=-\int_0^t S_{t-s}\mathbb P\operatorname{div}F(s)\,ds,\quad
 H=S_t a,\quad w=D(H\otimes H),\quad y=D(H\otimes w+w\otimes H).
$$
Use the following measures:
$$
 E_2=\tfrac12\mu_{H,H},\quad E_3=E_2+\operatorname{Re}\mu_{H,w},\quad
 E_4=E_3+\tfrac12\mu_{w,w}+\operatorname{Re}\mu_{H,y}.
$$
Each is a linear functional of the indicated initial moment functions since $H,w,y$ have degrees one, two and three. For instance the last term pairs one heat-evolved factor with three factors integrated through two heat-projected divergences. The projected heat kernels for divergence have integrable norm in space and time at positive viscosity. Equivalently use bounded spectral tests and the same convolutions. The energy approximations need not be positive.

Set
$$
 I_j(t)= E_j(t)-E(0)+2\nu |k|^2\int_0^t E_j(s)\,ds.
$$
The exact input $I$ uses $E=\mu_{u,u}/2$ in this formula, by the spectral energy balance. The pressure is orthogonal on each spectral set. Equivalently, $I$ integrates the real cross-measure with $-\operatorname{div}(u\otimes u)$, so **outward** transfer has the opposite sign. A nondecreasing energy error bound through time $t$ gives the input bound with factor $1+2\nu t$. The mean velocity is unchanged. Fourier transformation gives the corresponding error for low-pass correlations traced over velocity components, with factor two in raw units.

## 3. Proof of the upper bounds

The uniform estimates in Theorem 1 justify the translation Hilbert energy identity by taking bounded frequency projections and passing to the limit. The nonlinear term has zero total pairing by translation invariance and the divergence-free condition. Thus $\|u\|,\|H\|\le V$.

Write $z=u-H$ and $R=z-w$. In the equation for $z$, transport by $u$ is skew, the symmetric part of $\nabla H$ has norm at most $h=0.817$, and $\|H\cdot\nabla H\|\le V$. Hence, with removable value at zero,
$$
 \|z\|\le V a_1(t),\qquad a_1(t)=(e^{ht}-1)/h .
$$
For the supremum use the material equation for $z$ with source $-u\cdot\nabla H-\nabla p$. Section 2 of Theorem 1 yields
$$
 \|z\|_\infty\le Z(t)=\bar U(t)-1+\int_0^t\bar U(s)\,ds .
$$
Here $\bar U'=3.8\bar U\bar G$. Also $\|w\|\le Vt$. Put $c_1(t)=\int_0^t(1+\bar U)a_1\,ds$. Since
$R=D(u\otimes u-H\otimes H)$, pairing against a transverse test $g$ costs at most $\|\nabla g\|Vc_1/\sqrt2$. Indeed the tensor is symmetric and $\|\operatorname{sym}\nabla g\|=\|\nabla g\|/\sqrt2$ for solenoidal $g$ by the Fourier representation. The projected heat operator can only decrease this gradient norm. In particular
$$
 \|R_{\le1}\|\le Vc_1/\sqrt2,\qquad
 |\langle g,R\rangle|\le \|\nabla g\|Vc_1/\sqrt2
$$
also for general $g$ by first projecting. The two-point error in units $E_0$ is at most $2a_1$, by subtracting the two quadratic measures. At order three the error is bounded by $a_1^2+\sqrt2 c_1$, using $\mu_{z,z}/2$ and $\operatorname{Re}\mu_{H,R}$.

At order four the quadratic difference of $z$ and $w$ costs at most $\sqrt2 a_1 c_1$ after normalization. For the remaining cross-measure use
$$
 z-w-y=D(H\otimes R+R\otimes H+z\otimes z).
$$
To bound total variation test against any real frequency multiplier of modulus at most one, supported in the unit ball. At integration time $s$ let $\phi$ be that multiplier on $H(t)$ followed by $S_{t-s}$. The test is transverse, and its first and second derivative norms are each at most $V$. Complex-valued tests can be handled in the complex Hilbert norm with absolute values before taking real parts. The first two tensors pair against $R$ via $g=(\nabla\phi+(\nabla\phi)^\top)H(s)$. By the solenoidal identity, $\|H\|_\infty,\|\nabla H\|_\infty\le1$ and the product rule,
$$
 \|\nabla g\|\le \sqrt2(\|\nabla^2\phi\|+\|\nabla\phi\|)\le2\sqrt2 V.
$$
Use the preceding estimate for $R$ to obtain $2V^2c_1(s)$. The last tensor costs at most $V^2 Z(s)a_1(s)/\sqrt2$. Thus the normalized error is bounded by
$$
 L_4(t)=\sqrt2 a_1(t)c_1(t)+
   2\int_0^t\big(2c_1(s)+Z(s)a_1(s)/\sqrt2\big)\,ds .
$$
This proof needs no uniform bound on the initial second derivative.

The ratios $a_1/t$, $Z/t$ and $c_1/t^2$ are nondecreasing, using the increasing integrands after the substitution $s=t x$, and $Z'=\bar U+3.8\bar U\bar G$. Thus $L_4/t^3$ and the analogous lower-order normalized bounds are nondecreasing. In [verify.py](verify.py) each panel in comparison time has physical length at most its width times the left value of $e^{-f}$. Accumulate upper sums with right-endpoint integrands until the lower sum for physical time passes the requested horizon. Divide by the requested time power. The computation includes both the extra panel margin and the growth of all inner integrals.

## 4. Matched initial data for the lower bounds

Fix $k=0.9997$, $q=0.03$ so $q<1/2<k<1$ and $k^2+q^2>1$. Randomize translations of the periodic fields independently of a Haar orthogonal rotation of argument and velocity. For the second- and fourth-order comparisons use the field
$$
 r(A\cos(qz),\ B\cos(kx)-C\sin(kx)\cos(qz),\ 0),
 \qquad (A,B,C)=(0.59,0.50,0.625),\quad |r|\le1 .
$$
These starts have strict slack in the initial bounds. Squared speed and gradient are at most $A^2+B^2+C^2$ and $k^2(B^2+C^2)+q^2(A^2+C^2)$. The following simultaneous-increment estimate replaces the coordinate splitting in the original version.

For two physical points at distance $d$, set $\theta=kx$, $\phi=qz$ and use the unit vector
$$
 F(\theta,\phi)=(\sin\theta,\ \cos\theta\cos\phi,\ \cos\theta\sin\phi).
$$
Along the straight segment between the physical points its spherical length is at most $kd$ because the squared line element is $d\theta^2+\cos^2\theta\,d\phi^2$ and $q\le k$. Its endpoint angle $\alpha$ is at most both $kd$ and $\pi$. Consequently the squared chord is $4\sin^2(\alpha/2)\le(3/2)\alpha\le(3/2)kd$. To see the scalar inequality, maximize $\sin^2 y-3y/4$ on $[0,\pi/2]$. At the possible interior maximum $y=(\pi-\arcsin(3/4))/2$ we have $\sin^2 y=1/2+\sqrt7/8<3y/4$ by $\arcsin(3/4)<0.85$ and $\pi>3.14$. The endpoints also suffice. The same chord bound holds for a shift of $\theta$ by $\pi/2$.

Now $\partial_x a_2=-rk(B F_1+C F_2)$, $\partial_z a_2=rq C\sin\theta\sin\phi$ uses the third coordinate after a shift up to sign, and $\partial_z a_1=-rq A\sin\phi$ only needs the circle bound with speed $q$. Apply Cauchy–Schwarz to the first two components of **one** chord. Sum squares over the three distinct matrix entries to obtain
$$
 [\nabla a]_{1/2}^2
 \le \tfrac32\left(k^3(B^2+C^2)+kq^2 C^2+q^3 A^2\right)
 =\frac{122958617507079}{128000000000000}<0.961 .
$$
This uses no orthogonality between the increments in $x$ and $z$. All matched fields and the band predictions below are unchanged.

The first velocity is a free heat mode. The second is $r e^{-\nu k^2t}\operatorname{Re}(e^{ikx}f(t,qz))$ with
$$
 \partial_t f=\nu q^2\partial_{\theta\theta} f-i r k A e^{-\nu q^2 t}\cos\theta\, f,\qquad
 f(0,\theta)=B+iC\cos\theta .
$$
Write its vertical mean as $BH(rx)+CK(rx)$ with $x=kAt$. For fixed $t,\nu,q$ the real functions $H,K$ are respectively even and odd. Iterate this scalar equation in the interaction term. After $n$ steps each walk moves by $\pm1$ at each step with weight $1/2$ and is integrated over an ordered time simplex. Only returns to zero contribute. The phase is $(-i)^n$ starting from one and $i(-i)^n$ starting from cosine. After taking out the argument power each coefficient is bounded by $1/n!$. At zero damping the first terms are $H=1-x^2/4+\cdots$, $K=x/2-x^3/16+\cdots$, by the cosine averages. Each absolute coefficient of order $n$ decreases at most by the factor $\exp(-[n+(n+1)^2]\nu q^2 t)$ in the sense that it is at least this fraction of its undamped value. The vertical frequency never exceeds $n+1$.

In particular set $m=q^2/(100\cdot8)$, $P=HK$. For $|y|\le0.09$,
$$
 P(y)=p_1 y-p_3 y^3+\rho,\quad
 (1-2m)/2\le p_1\le1/2,\quad
 (3/16)(1-24m)\le p_3\le3/16,\qquad
 |\rho|\le0.28|y|^5 .
$$
For the linear term the incoming cosine damps before the step and the shear itself decays. In the cubic coefficient the $K$ term alone costs at most $19m$ in the damping exponent. The order-two term of $H$ times the order-one term of $K$ costs at most $(11+2)m$. Either is below $24m$. For the remainder sum $(2|y|)^n/n!$ starting at five. Thus $P(y)>0.497 y$ for $0<y\le0.09$. Similarly $1-H(y)^2>0.49y^2$ there, retaining the order-two coefficient (vertical frequency at most two) and bounding the remaining even terms by the exponential tail starting at four.

Only the vertical mean of the second component contributes to the selected band. Comparing a law of $r$ with its reflection $-r$, the signed half difference in band energy divided by $E_0$ is
$$
 \frac{2BC e^{-2\nu k^2t}}{A^2+B^2+C^2/2}
 \frac{\mathbb E[r^2 P(rx)]}{\mathbb E r^2}.
$$
The low ball also includes the first velocity, identical in energy on both sides.

* Order two. Take $r=1$ versus $-1$. The tensor data agree including the mean. The expression exceeds $0.229t$.
* Order four. Use $r=1$ with probability $1/9$ and $r=-1/2$ otherwise, versus the reflected law. All even moments agree, the initial mean is zero by phase averaging and the cubic moment of $r$ vanishes. Thus every joint moment through four agrees. Here $\mathbb E r^2=1/3$, $\mathbb E r^5=1/12$ and $\mathbb E|r|^7/\mathbb E r^5=17/12$. The linear term cancels. The remaining numerator before division by $\mathbb E r^2$ is negative with absolute value above $0.182 x^3\mathbb E r^5$, giving a normalized half gap above $0.0072t^3$. In both sign comparisons isotropy gives the same single-point velocity distribution.
* Order three. Take $C=0$, $A=0.70$, $B=0.57$, $r=1$ versus an equal mixture of the two individual shears with corresponding amplitudes multiplied by $\sqrt2$. Both cases have strict slack in the initial bounds by the same calculation. Covariances agree and odd moments vanish by phase symmetry. The separate shears do not interact. The normalized half loss from the interacting pair is $B^2 e^{-2\nu k^2 t}(1-H(x)^2)/(2(A^2+B^2))>0.047 t^2$.

Each difference has constant sign for all earlier positive times. The cumulative input adds $2\nu k^2$ times the time integral of the band energy difference with the same sign. For each indistinguishable pair one of the two errors is at least the half gap. This proves the lower bounds, using [the exact comparisons](verify.py).

### Passage to mixing laws

Apply the localization in the [mixing corollary of issue 644](https://github.com/DTitovAI/physics-commons-research/blob/62c69ad65458012789ab607ca474c44b650635a5/pc-714-broadband-closure/third-order.md) to these periodic pairs. In detail, take a unit-intensity Poisson process thinned to centers with no other original point within three units. Dilate by $R$ and place independent samples at the centers using $\operatorname{curl}(\eta_R\operatorname{curl}(-\Delta)^{-1}a)$ with the periodic inverse on nonzero frequencies and a smooth cutoff equal to one out to $R-\sqrt R$ and zero past $R$. Supports are separated by $R$. The derivative costs of the cutoff are $O_j(R^{-j/2})$. The strict slack preserves all initial bounds for large $R$. Each localization is linear in the mark field, including its potential which is a fixed differential operator on these finitely many radii by polynomial interpolation. Independence preserves matching at all positions. The dependence range is at most $8R$ and the evolved laws are mixing as translation-equivariant factors.

With phases taken relative to the origin and a common underlying point process, every compact set is eventually inside one untapered packet or outside all packets, almost surely. The limiting law is the periodic ensemble mixed with zero at a fixed positive coverage probability. Initial weighted $L^2$ convergence with weight $(1+|x|^2)^{-2}$ follows by domination. The weighted stability bound in Theorem 1, §4 and uniform gradient bounds give convergence of velocities locally uniformly in space at each time. Thus the positive energy spectra converge weakly by convergence of their Fourier transforms including masses. The limiting radii $q,\sqrt{k^2+n^2q^2}$ avoid the two band boundaries. The energy and its weighted viscous integral converge on the band by bounded convergence. The same coverage factor multiplies the initial energy. This passes all strict lower bounds for sufficiently large finite $R$ at fixed positive $t,\nu$. No range bound uniform in the tests is required.
