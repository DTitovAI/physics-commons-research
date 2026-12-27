# Scope and adversarial checks

## Which assertion was tested?

The [roadmap question](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E2/) asks for a common strictly positive threshold in the trace channel in a specified reconstructed phase. We prove theorems on its positive spectral representation. The additional input for a positive threshold would be a summable sequence of certified shortfalls for that phase, or an independent bound on the entire remaining sum. No such Wilson estimate follows from computing finitely many ratios. This is an internal check.

## Comparison with previous results

* [#6421](https://github.com/OpenRSI-Foundation/physics-commons/issues/6421), especially [Part II](https://github.com/DTitovAI/physics-commons-research/blob/c4e6f282f8e5409c86b236bf8ed94d1d1e301125/pc-141-ym-e2-trace/2-tail.md), gives the two integral identities and the limiting ratio. [Part III](https://github.com/DTitovAI/physics-commons-research/blob/c4e6f282f8e5409c86b236bf8ed94d1d1e301125/pc-141-ym-e2-trace/3-resolution.md) shows the limitations of every fixed finite list in the spectral class. Our failure example uses a series with infinitely many terms on a prescribed grid and a single spectrum. It is specific to the shortfall series.
* [Haoyu Sun #7266](https://github.com/OpenRSI-Foundation/physics-commons/issues/7266), [proof](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/1a5a825f38239d9ca9e3ba957b9d0ab9daa94f0a/ym-e2/proof.md), Lemma 2.2 and Theorem 1 already give increasing $r$ and an upper bound on $M$. The inversion at one scale is immediate from that work. The drift identity (4), the window criterion with its sharp grid condition and the two-input envelope go further. Our strict comparison uses the variational constant for $B$ in Theorem 2(3), even before its further elementary relaxation. Theorem 2(2) there optimizes at fixed scalar energy-density pair, which is a different constraint.
* [#9980](https://github.com/OpenRSI-Foundation/physics-commons/issues/9980) and [#9992](https://github.com/OpenRSI-Foundation/physics-commons/issues/9992) treat marker selection and paired measurements. The example in §6 matches every bounded measurable statistic of the joint response vector against all allowed marker powers, including all cross moments at arbitrary positive times. Increasing the marker degree or assuming the phase is directly available changes the information.
* Background on special functions includes [Segura](https://arxiv.org/abs/2105.02524) on Bessel ratios and the NIST formulas linked in §1. No novelty claim is made for Bessel identities, ratio monotonicity, the variational method or the use of an effective mass. Searches of related problem submissions, special-function results and position-space measurements did not establish general priority.

## Tests of the derivation

1. A single shell must give zero deficit at every scale. The shell equation is also obtained by differentiating $F'=-a^3G$ and substituting the Bessel formulas in (1). In the $R$ calculation the variance from differentiating the tilt has a minus sign. In detail, $aR'=\mathbb E_a[xr'(x)]-\mathrm{Var}_a(r(x))$. Using $4R+\mathbb E_a[r^2]$ without subtracting the variance would spoil (4).
2. Replacing the overlap by mere coverage fails at exactly $a_{n+1}=\lambda a_n$. Each crossing in §4 is placed slightly before the next start. The proof bounds the sum of the errors between crossings using total variation. A pointwise small bound per interval would be inadequate on a grid with arbitrarily many samples between crossings. The truncated nine-mass calculation illustrates this effect. Every finite truncation has positive edge.
3. The upper bound for $G$ must hold for all mixtures. Optimizing one shell with the given $B/G$ fails below contact. The two-shell sequence preserves both inputs exactly and has a higher limiting response in that regime. The two-zero argument applies only to affine functions with positive slope and nonnegative intercept. Those are all that are used.
4. A zero edge need not be an atom at zero. The weights in §§4 and 6 keep the inverse squared-mass moment finite. In §6 the two fixed positive shells alone only demonstrate ambiguity of the value. Also, the projected Gram matrix can agree despite the nonzero cost of a quartic term in isolation.

## Integer certificate at twice the separation

The last part of [check.py](check.py) uses integer endpoints and rational arithmetic independently of the earlier floating point diagnostics. For $n=1,2$ set
$$
 f_n(t,x)=\tfrac12(t^{n-1}+t^{-n-1})e^{-x(t+1/t)/2}.
$$
Changing variables $t=e^v$ gives $K_n(x)=\int_1^\infty f_n(t,x)\,dt$. We evaluate at $x$ between $3/2$ and $16/5$. Beyond 49 the integral is at most $\int_{49}^\infty t e^{-3t/4}dt<68(2/5)^{36}<10^{-12}$, since $e>5/2$. On the complex disk of radius $1/2$ about any real $t\ge1$, the modulus is bounded by
$(t+1/2+8)e^{-3(t-1/2)/4}/2<6$.
Indeed the real part of the reciprocal is positive. Cauchy's estimate bounds the fourth derivative by $4!\,2^4\,6$. Composite Simpson quadrature on $[1,49]$ with mesh $1/256$ has error at most $48\cdot4!\,2^4\,6/(180\cdot256^4)$. For each exponential start with $1-y\le e^{-y}\le1-y+y^2/2$ at the argument divided by $2^{36}$. Square 36 times with outward integer rounding in units of $10^{-24}$. All Simpson weights are positive.

For $f(x)=xK_1(2x)/(2K_2(x))$ the logarithmic derivative $xf'/f$ is $4+r(x)-2xK_2(2x)/K_1(2x)$. The intervals prove opposite signs, positive at $l=1.5973$ and negative at $u=1.5979$. The unique peak from §5 lies between them. Bound it below by $f(l)$ and above by $uK_1(2l)/(2K_2(u))$ using monotonicity of the Bessel functions. For the prior constant evaluate its defining supremand at $2.29$. All printed strict decimal bounds follow by rational comparisons. The diagnostic location of the peak, the other numerical maxima and the example table are illustrative only.

