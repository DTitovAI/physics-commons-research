# Finite powers. Cancelling an in-band cubic and charging the remaining error

## F1. Claim and references

Use [the physical model](proof.md) with $D=\pi^{-2}$, $\gamma=P=1$ and $v=\sigma^2$. Here $K=-\partial_{tt}/\pi^2$. We also treat the companion model adding $-\alpha KU$ to the drift, for each fixed $0<\alpha\le1/20$. In both, the propagation band is unrestricted. The launch and coherent receiver use the same band as in [#13428](https://github.com/OpenRSI-Foundation/physics-commons/issues/13428). There is no access to the optical noise realization.

**Theorem 2.** At each row the capacity in bits per normalized time unit strictly exceeds the stated threshold. The column $p$ is the variance per launch coordinate before conditioning, under a common power ceiling of one.

| $\alpha$ | $p$ | $v=\sigma^2$ | Threshold |
|---|---:|---:|---:|
| 0 | .064 | .001 | 4.58 |
| 0 | .036 | .0001 | 6.97 |
| $(0,.05]$ | .050 | .001 | 4.09 |
| $(0,.05]$ | .025 | .0001 | 6.33 |

Use the auxiliary odd circle of [§2](proof.md), ordinary orthonormal modes, and brackets for normalized spatial averages. Draw independent circular Gaussian launch coefficients of variance $p$ across the band. The physical line launch uses the corresponding $b$ time coordinates with sinc translates, as in [the previous line comparison, §7](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/line.md). Put $M=p+vz$, $\kappa_l=(2l/b)^2$ on the band, and
$$
 m=b^{-1}\sum_l \left(p e^{-2\alpha\kappa_l z}+v\int_0^z e^{-2\alpha\kappa_l s}\,ds\right).
$$
Thus $M(1-2\alpha z/3)\le m\le M$, with equality $m=M$ at zero loss. The decoder uses a deterministic band reference $X$ from each candidate launch. For the analysis only, add a wave $G_0$ starting at zero driven by the same optical Brownian motions as the physical field on the circle. Write $V=X+G_0$. The equations are
$$
 X'=-(\alpha+i)KX-2im X-iR,\qquad
 dG_0= (-(\alpha+i)K-2im)G_0\,dz+\sqrt v\,dB,
$$
$$
 R=\begin{cases}
 \Pi((|X|^2-2p)X),&\alpha=0,\\
 0,&\alpha>0 .
 \end{cases}                                                     \tag{F1}
$$
At zero loss the cubic in the candidate is the exact band Galerkin drift with an additional scalar phase $2vz$. This projection is a receiver computation only. At every fixed distance the $X$ coefficients are again independent Gaussians of variance $p$. Indeed the time-dependent Hamiltonian is the sum of the kinetic energy, half the fourth-power integral and $2vz$ times the mass, on the band. The flow preserves real volume and mass, exists in both directions on the finite interval and preserves the Gaussian density. $X$ and $G_0$ are independent. For positive loss the reference is linear and the two sets of mode variances are the two terms of $m$. In either case $V$ has pointwise variance $m$.

## F2. Three simultaneous comparisons

Below $U$ denotes the actual noisy field on the circle. Set
$$
 W=U-V,\quad y=[|W|^2],\quad j=[|U-X|^2],\quad
 G=[|U|^4+2\bar W KW],\quad g=G-2M^2 .
$$
The last expression under the spatial integral is interpreted as the integrated quadratic form. Initially $y=j=0$ and $g=o_{\Pr}(1)$. Put $u=U/\sqrt m,\ \xi=V/\sqrt m,\ w=W/\sqrt m,\ x=X/\sqrt m$. The three tests use the pairs
$$
 (A,R_A)=(\xi,R/m^{3/2}),\quad(K\xi,KR/m^{3/2}),\quad(x,R/m^{3/2}).
$$
For each let
$$
 T_A=[(|u|^2-2)\operatorname{Im}(\bar A u)-\operatorname{Im}(\overline{R_A}w)] .
$$
In the sense of drift inequalities with cumulative errors tending uniformly to zero in probability,
$$
 y'\le -2m^2T_\xi,\quad g'\le -4m^2T_{K\xi},\quad
 j'\le v-2m^2 T_x.                                               \tag{F2}
$$
In fact the equation for $W$ contains the forcing $-i((|U|^2-2m)U-R)$ with the additive noises cancelled. Pair with $W$ to get the first bound. For the second, differentiating the fourth power cancels the term involving $KU$ from the derivative of the $W$ form. The Itô correction $4v[|U|^2]$ is at most $4vM+o_{\Pr}(1)$, cancelling the derivative of $2M^2$. The terms from loss are nonpositive, since $\Re[|U|^2\bar U KU]$ equals the average of $(|U|^2|U_t|^2+(\partial_t|U|^2)^2/2)/\pi^2$. For $j$ the term containing $R$ also pairs with $G_0$. Its spatial mean is negligible by independence, centering and F5 below. Itô adds $v$.

The mass and original Hamiltonian estimates in [the earlier coding argument, §2](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/coding.md) are unchanged. In detail, $[|U|^2]$ has drift $v-2\alpha[\bar U KU]$. The Hamiltonian $[\bar U KU+|U|^4/2]$ has drift at most $v/3+2v[|U|^2]$. Stop at large thresholds, apply the bracket bounds in [§4 of the noise estimate](proof.md) and then remove the stops. The same proof applies to $j$ because $X$ has no martingale part and its mass stays bounded in probability. Thus for
$$
 H_*=p^2+(p+v)/3+2pv+v^2
$$
we may use $M-2\alpha z H_*\le[|U|^2]\le M$ and Hamiltonian at most $H_*$ up to $o_{\Pr}(1)$, uniformly. The initial derivative average is at most $p/3+o_{\Pr}(1)$.

## F3. A pointwise quadratic bound with a random coefficient

All moment replacements in this section have integrated errors specified in F5. Each $A$ is of the form $a\xi+\beta Z$, with $Z$ an independent standard circular variable at a fixed point, $a$ real and $\beta\ge0$. Write $s=|\xi|^2$, $\delta=|u|^2-s$ and let $Y,S$ bound
$$
 [|w|^2]\le Y,\qquad [|u|^4]-2+4[|w|^2]+4(1-[|u|^2])\le S .
$$
Take nonnegative upper bounds. The identities $[\!s\!]=1+o(1),[s^2]=2+o(1)$ give
$$
 [\delta^2+2s|w|^2]\le S-4[(s-2)\Re(\bar\xi w)] + o(1).
 \tag{F3}
$$
This follows by expanding $\delta^2$ and replacing $2\Re(\bar\xi w)$ by $|u|^2-s-|w|^2$ in the constant part. In particular
$$
 [|w|^4]\le 3 C+o(1),\qquad C=S+4\sqrt{2Y}.
$$
Indeed $|w|^4\le3(\delta^2+2s|w|^2)$ pointwise by minimizing over $\xi$ at fixed $w$, and $\mathbb E s(s-2)^2=2$.

We bound $-T_A$, the sign in (F2). The constant term $-[(s-2)\Im(\bar A\xi)]$ tends to zero. The term linear in $w$ is the real pairing with $-i((2s-2)A-\xi^2\bar A-R_A)$. Remaining terms are
$$
 -|w|^2\Im(\bar A\xi)-\delta\Im(\bar A w).
$$
Bound the last by $\mu\delta^2+|A|^2|w|^2/(4\mu)$, $\mu>0$. Then (F3) gives
$$
 -T_A\le \mu S+[\Re(\bar L w)+H|w|^2]+o(1),
$$
$$
 L=-i((2s-2)A-\xi^2\bar A-R_A)-4\mu(s-2)\xi,\qquad
 H=|A|^2/(4\mu)-2\mu s-\Im(\bar A\xi).
$$
In the two Gaussian coordinates the Hermitian matrix of $H$ has trace $\tau=(a^2+\beta^2)/(4\mu)-2\mu$ and determinant $-3\beta^2/4$. Hence $H\le l B$ with $B$ the squared modulus of one standard circular Gaussian coordinate, where any
$$
 l>0,\qquad l\ge \tfrac12(\tau+\sqrt{\tau^2+3\beta^2})
$$
suffices. A missing independent coordinate in the scalar case is unnecessary, since then $H=\tau s$ and we take $B=s$.

Given integers $r>T>0$, clip $B$ at $T$. The excess costs at most $l\sqrt{6C}e^{-T/2}$ by Cauchy–Schwarz and $\mathbb E(B-T)_+^2=2e^{-T}$. Completing a square with $l(r-\min(B,T))$ gives
$$
 -T_A\le\mu S+lrY+l\sqrt{6C}e^{-T/2}
       +\frac{N_2}{4l}J(T,r)+o(1),                                \tag{F4}
$$
where $N_2$ bounds $\mathbb E|L|^2$ up to vanishing errors and
$$
 J(T,r)=\min_{0\le k\le16}
 \left(\sum_{j=0}^k\frac{m_j}{r^{j+1}}+
             \frac{m_{k+1}}{r^{k+1}(r-T)}\right),
 \qquad m_j=(j+1)!(j^2+j+2)/2 .
$$
To justify this use the finite geometric expansion of $1/(r-\min(B,T))$ and the following fact.

**Moment bound.** $L$ belongs to circular Gaussian chaos of holomorphic degree two and antiholomorphic degree one, with all linear contractions subtracted. This follows for $(s-2)\xi$ and $(2s-2)A-\xi^2\bar A$ by the real covariance. For $R_A$ it follows by integrating the Wick cubic projected in (F1). Rotate to put the coordinate in $B$ first. Expand the Wick polynomial by grouping factors of this coordinate. The possibilities in that coordinate are $1,z,\bar z,z^2,|z|^2-1,(|z|^2-2)z$. Their coefficients in the other coordinates have different pairs of remaining Wick degrees, hence are orthogonal even with the weight $B^j$. This orthogonality follows by taking the expectation of the product of two Gaussian exponentials with self-contractions removed, or by pairing only across the two polynomials. Dividing each weighted squared moment by its unweighted one gives respectively
$$
 j!,\quad(j+1)!,\quad(j+1)!,\quad (j+2)!/2,\quad
 j!(j^2+j+1),\quad m_j .
$$
All are at most $m_j$. This proves $\mathbb E B^j |L|^2\le m_j\mathbb E|L|^2$ without independence of $B$ and $L$, and proves (F4).

## F4. The gain from a predictable cubic

One may use the following bounds, with errors vanishing as the circle grows. In the last column put $h=(p/M)^3$ at $\alpha=0$ and $h=0$ for positive loss.
$$
\begin{array}{c|ccc}
 A & a^2+\beta^2\ \text{at most}&\beta^2\ \text{at most}&\Delta_A\\ \hline
 \xi&1&0&4h/3\\
 K\xi&M/(5m)&4M/(45m)&8h/315\\
 x&p/m&vz/m&4h/3
\end{array}
\qquad
 N_2=2(a^2+\beta^2)+4\beta^2+32\mu^2-\Delta_A .
 \tag{F5}
$$
Use the upper estimates in the expression for $N_2$. For $K\xi$ apply $\kappa^2$ and $(\kappa-1/3)^2$ to mode variances bounded by $M/m$ and average. The limiting unweighted means are $1/5,4/45$. For $x$ bound the residual variance by using $\xi$ as predictor. Without $R_A$, the first cubic in $L$ is
$$
 a(s-2)\xi+\beta((2s-2)Z-\xi^2\bar Z).
$$
The two terms are orthogonal and their squared norms in probability are $2a^2,6\beta^2$. Their inner products with $(s-2)\xi$ are real, so the term with multiplier $-4\mu$ adds $32\mu^2$. The real-covariance statement also holds for $R_A$ by the real mode multipliers and Wick pairing at one spatial point.

It remains to prove the subtractions at zero loss. Put $\rho=p/M$. At each distance condition on the whole current $X$. For $A=\xi$ and for $A=x$, the conditional expectation of $(2s-2)A-\xi^2\bar A$ is $(|x|^2-2\rho)x$. Its orthogonal band projection is $R_A$. The inner product at one point equals the expected spatial inner product by translation invariance. Thus the saving is precisely the squared norm of the projected cubic. For $A=K\xi$ the conditional expectation is
$$
 2|x|^2 Kx-x^2\overline{Kx}-2\rho Kx .
$$
These identities follow by expanding the independent centered wave in $V$ and cancelling the two contractions involving $KG_0$ in the last expression.

For the Fourier calculation let $a_1,a_2,c$ be independent uniforms on $[-1,1]$, $w_0=a_1+a_2-c$, and $I=\mathbf 1_{\{|w_0|\le1\}}$. A symmetric multiplier $F(a_1,a_2,c)$ on the Wick cubic has squared norm $2\rho^3\mathbb E|F|^2$ in the large-circle limit. Indeed the modes each have variance $\rho$ in the orthonormal basis, the three mode sums carry a factor $b^{-3}$ after squaring, and the two unbarred factors can pair across in two orders. The finite grid tends to the displayed integrals by Riemann sums. The multiplier for the projected cubic is $I$, giving $2\rho^3\mathbb E I=4\rho^3/3$. For the kinetic test the conditional multiplier is $a_1^2+a_2^2-c^2$ and the subtracted multiplier is $w_0^2I$. The saving is therefore
$$
 2\rho^3 \mathbb E I\left(2(a_1^2+a_2^2-c^2)w_0^2-w_0^4\right)
 =2\rho^3(2\cdot4/63-4/35)=8\rho^3/315 .
$$
Here $a_1,a_2,-c$ can be permuted. For all three integrals use the density $(2-|w_0+c|)/8$ on $[-1,1]^2$ after imposing $I$ and integrating out $a_1,a_2$. Thus the $K$ test gains much less than the mass test, but its saving has a definite sign.

## F5. Why these replacements apply along the propagation interval

The fluctuations used in F2–F4 are spatial means of functions of $X,G_0$ at a single distance. At that distance these are independent band Gaussian vectors even in the nonlinear reference case. We never differentiate the flow of $X$ to obtain concentration.

Here are details of a variance estimate. At fixed $z>0$ linear fields in those functions are Fourier multipliers on independent standard Gaussian coefficients, with operator norms bounded independently of $b$ into ordinary spatial $L^2$. This includes a standardized residual $Z$ whenever used, since its limiting variance before standardization is positive at fixed $z$ in the nonscalar cases. The one-point variances after standardization are bounded uniformly even as $z$ decreases to zero. The fields $R_A$ add a cubic followed by $\Pi$ or $K\Pi$, both contractions. Their pointwise second moments are bounded by stationarity and the integrated norm inequality. Any fixed higher moments are bounded by the second moment bound and the fixed Gaussian polynomial degree. For instance expand into Wick degrees, pair the factors in the even moment and apply repeated Cauchy–Schwarz to each complete contraction, with constants depending only on the degree and moment. These estimates are uniform in distance since $m$ stays bounded below. All translated fields use the same translation-invariant joint law.

For a polynomial spatial average, differentiate with respect to the real Gaussian coordinates and apply Gaussian Poincaré. Each direct derivative is the adjoint of a bounded linear multiplier applied to a test polynomial divided by $b$, giving expected squared norm $O_z(1/b)$. A derivative through $R_A$ first pulls the test polynomial through the adjoint of $\Pi$ or $K\Pi$ and then multiplies it by a polynomial of degree at most two in $X$. The pulled-back test has uniformly bounded pointwise second moment by stationarity and contraction and bounded fourth moment by its fixed degree. Cauchy–Schwarz therefore gives the same squared derivative bound. The excess statistic $(B-T)_+^2$ involves only direct derivatives of polynomial growth and obeys the same estimate. This proves vanishing fluctuations at each fixed positive distance, including for the constant terms dropped in F2–F3, whose expectations vanish by independence or real covariance.

Integrating the mean absolute fluctuations over distance gives $o(1)$ by dominated convergence and the uniform moment bounds. The same holds for the square roots used in the estimates by $|\sqrt u-\sqrt v|\le\sqrt{|u-v|}$. There are only finitely many choices of constants for a fixed certificate. In F3, up to first exit from each box, $Y,S$ are deterministic bounds with at most vanishing mass errors. This justifies cumulative errors $o_{\Pr}(1)$ also for integration up to a random exit distance. No independence between $U$ and the reference, or across distances, is used.

## F6. Enclosing all three comparisons

For each row let $\bar\alpha=0$ or $1/20$ respectively. On a propagation slab $[l_0,l_1]$ set
$$
 M_-=p+vl_0,\quad M_+=p+vl_1,\quad f=1-2\bar\alpha l_1/3,\quad m_-=M_- f.
$$
Thus $m\ge m_-$ and $M/m\le1/f$. Use the bounds in (F5) with $M/m$ replaced by $1/f$, $p/m$ by $p/m_-$, $vz/m$ by $vl_1/m_-$, and in the subtractions use $h=(p/M_+)^3$ for zero loss. For trial nonnegative ceilings $y_*,g_*$ put
$$
 Y=y_*/m_-,\qquad
 S=2/f^2-2+g_*/m_-^2+4Y+8\bar\alpha l_1 H_*/M_- .
 \tag{F6}
$$
Indeed $[|U|^4]\le G$, and $[|U|^2]\ge M-2\alpha zH_*+o_{\Pr}(1)$ with positive deterministic lower term. These choices suffice for F3 up to vanishing errors.

For each test choose $\mu,T,r,l$ once for the slab. Denote the right side of (F4) without its vanishing error by $Q_A$. With $\Delta z=l_1-l_0$ and $d_0=2M_+^2\Delta z$ use
$$
 y_{\rm out}=y_{\rm in}+d_0Q_\xi,\quad
 g_{\rm out}=g_{\rm in}+2d_0Q_{K\xi},\quad
 j_{\rm out}=j_{\rm in}+v\Delta z+d_0Q_x .
 \tag{F7}
$$
Start with deterministic bounds zero up to errors tending to zero in probability. Accept a slab only when the first two outputs, rounded upward, are **strictly** below their respective trial ceilings. The right sides bound growth also to every intermediate time, since the estimated slopes are nonnegative. Hence up to a first hit the same inequalities give a strict margin with probability tending to one, precluding a hit by continuity. Induction over the fixed finite mesh proves the last output bounds $j(1)$ up to $o_{\Pr}(1)$. Neither the mesh nor the proof calls for a numerical discretization of the optical field.

[Witness data](witness.json) are grouped by row in F1. At distance $(i/n)^2$ use the first entry whose initial integer is at least $512i/n$, for the slab ending there. The three triples are $(100\mu,T,r)$ for $\xi,K\xi,x$. These are feasible choices found by exploratory searches, with no optimality requirement. For the spectral ceiling use an upward square root and check $l>0,\ l(l-\tau)\ge3\beta^2/4$ at the upper inputs. The geometric costs use integer factorials. The exponential tail bound is the reciprocal of a lower Taylor sum for $\exp(T/2)$.

## F7. Distortion, line receiver and rate

Let $J_*$ be the final $j$ bound and $0<a_0<1$ a deterministic receiver gain. For the full field
$$
 [|a_0 U-X|^2]=a_0 j+(1-a_0)([|X|^2]-a_0[|U|^2]).
$$
The final reference has $[|X|^2]\le p-2\alpha p(97/300)+o_{\Pr}(1)$ by Gaussian concentration and $e^{-t}\le1-t+t^2/2$ for $t\ge0$, using the limits of the first two $\kappa$ moments and $\alpha/5\le1/100$. Contract onto the observed band and include the independent detector noise, with vanishing normalized cross term as in [§5](proof.md). Since $v=\sigma^2$, a sufficient squared distortion per slot is
$$
 d_*=a_0J_*+(1-a_0)(p-a_0(p+v))+a_0^2v
     +2\bar\alpha(1-a_0)(a_0H_*-97p/300)_+ .
 \tag{F8}
$$

Condition on the launch energy shell $b(p\pm\eta)$, meaning the interval between those endpoints. Its probability tends to one and $p+\eta<1$ for small $\eta$. On the line and circle use the same unitary time coordinates, so the shell tests and energy ceilings coincide. All high probability comparisons survive conditioning. At zero loss the candidate flow preserves this shell and the Gaussian law. At positive loss its inverse real Jacobian costs a factor
$\exp(2\alpha\sum_l\kappa_l)\le\exp(2\bar\alpha b/3)$ in the density bound, with no increase in the outer radius. Use the smooth receiver and volume estimate of [§5](proof.md), with gain applied to the observations only. The line comparison for Gaussian launches is [the earlier line proof, §§7–8](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/line.md) at zero loss and [the corrected positive-loss comparison, §3](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/filtered.md) for each fixed $\alpha>0$. These compare the actual noisy observations, independently of the decoder's choice of reference. The circle length tends to infinity and the physical receiver always has only the specified block of samples. Thus
$$
 C\ \ge\ \log_2\left(p e^{-2\bar\alpha/3}/d_*\right).
 \tag{F9}
$$

Here are sufficient upward roundings for the first enclosure with $n=1024$. The distortion is rounded independently of the displayed $J_*$.

| $p$ | $a_0$ | $J_*$ upper | $d_*$ upper |
|---|---|---|---|
| .064 | .963965 | .001756612 | .002670909 |
| .036 | .993252 | .000188539 | .000286890 |
| .050 | .952457 | .001944493 | .002838852 |
| .025 | .990074 | .000200278 | .000298613 |

[Integer enclosure](certify.py) uses units of $10^{-25}$ for upward operations, a degree-nine lower Taylor bound on $e^{-2\bar\alpha/3}$ and compares the 100th power of the rate argument to an integer. [Rational replay](replay.py) uses $n=2048$, separate gains, exact fractions with upward rounding, a different exponential bound and a Horner computation of the geometric cost. It uses the same analytic bounds and witness triples. Both prove the strict F1 thresholds. The upper bounds remain $\log_2(1002)$ and $\log_2(10002)$ respectively at the two noise levels. The intervals still have positive width.
