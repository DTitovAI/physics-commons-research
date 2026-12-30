# A common prediction curve for band storage and sparse loss measurements

## 1. Result and relation to the question

For [PC-91476](https://github.com/OpenRSI-Foundation/physics-commons/issues/14362) the answer is **yes**. The rescaling in the question is
$$
 \boxed{c=\frac12\int_{-1}^0
 \frac{dx}{\sqrt{(-x)(1-x)(1+x)(4+x)}}
 =\int_0^{\pi/2}\frac{du}{\sqrt{(1+\sin^2 u)(4-\sin^2 u)}}.}
$$
It is about 0.69916429. In the units of the question the limiting worst-case difference in relaxation modulus at time $\tau n^3$ is $F(c\tau)$, uniformly over the allowed loss grids.

X. Zhang and Z. Cui's [proposal note, §§3–5 and 8–12](https://github.com/DelicateNorman/rheology-prediction-horizon/blob/c37691ab2410919d103529bd4188c32624000c64/proof.md) gives the exact-moment limit, the cubic horizon and different upper and lower time rescalings. We use their exact-moment principle, recalled with proof in §6. The new steps are to match the costs of the storage data from both sides by a change of coordinate and prove that this nonlinear change still gives asymptotically one odd moment per loss sample. Control of a bounded **sum** of even and odd terms will matter because separately they can be very large. For general background on the inverse problem for Stieltjes data see [Y. Grabovsky](https://arxiv.org/abs/2101.02775).

A difference $\sigma$ of probabilities on $0\le r\le1$ is exactly a real measure of mass zero and total variation at most two (add common mass to its Jordan parts). Put $x=r^2$ and $w=\omega^2$. We impose
$$
 \left|\int\frac{w}{x+w}\,d\sigma\right|\le e^{-n^2}\quad(1\le w\le4),
 \qquad
 \left|\int\frac{\sqrt w\,r}{x+w}\,d\sigma\right|\le e^{-n^2}
 \quad(w=w_i=\omega_i^2).
$$
The supremum of $|\int e^{-tr}\,d\sigma|$ is $D_n(t;\Omega)$. There are $n$ distinct $\omega_i\in[1,2]$ with mutual separation at least $1/(2n)$. In the reference problem $B_k(t)$ the constraints instead annihilate powers through $k$, and $F(\tau)=\limsup_k B_k(k^2\tau)$.

## 2. Converting the storage band into a polynomial budget

Write
$$
 p(z)=z(1-z)(1+z)(4+z),\quad
 A=\int_0^1\frac{dx}{\sqrt{p(x)}},\quad B=2c,\quad
 \alpha=\pi B/A,\qquad
 \theta(x)=\frac{\pi}{A}\int_0^x\frac{dz}{\sqrt{p(z)}}.
$$
Use the variables $Y=\sin^2(\theta/2)$ and $s=\sqrt Y$. The inverse $x=X(Y)$ is analytic on a complex neighborhood of $[0,1]$, is strictly increasing there on the real segment, and has nonzero derivative including both ends. Indeed the primitive near either endpoint differs from its endpoint value by a nonzero multiple of a square root times an analytic unit. In particular
$$
 r=s\,U(Y),\qquad U(Y)=\sqrt{X(Y)/Y},\qquad U(0)=\lambda=2A/\pi .
$$
Here $U$ is analytic and nonvanishing on a sufficiently small neighborhood.

We need two estimates with the **same** exponential rate.

1. If the storage constraint holds, then
$$
 |\int\cos(j\theta)\,d\sigma|\le C e^{j\alpha-n^2}\qquad(j\ge1).
 \tag{1}
$$
2. For any fixed $0<\beta<\alpha$, every storage kernel $w/(X(Y)+w)$, $1\le w\le4$, admits a polynomial approximant of degree $M$ in $Y$ with uniform error at most $C_\beta e^{-\beta M}$.

Here are details of the complex variable argument. Continue the primitive from $(0,1)$ through the upper half-plane with positive derivative on that segment. It maps onto the rectangle with vertices $0,\pi,\pi+i\alpha,i\alpha$, corresponding to $0,1,-4,-1$. Indeed the derivative has constant direction on each intervening real boundary arc, turning by a right angle at every simple root. It is regular and nonzero in the coordinate $1/z$ at infinity. The bottom and left sides have the stated lengths and closure fixes the others. This boundary correspondence is one-to-one, and the argument principle gives the conformal map. Reflection in the real axis gives the lower continuation.

The function $\cos(j\theta(z))$ extends across the real axis except on $[-4,-1]$. On the vertical sides its values are real, and at the bottom corners the even expansion removes the square roots. It is regular at infinity and the two traces on the cut have magnitude at most $e^{j\alpha}$. Subtract its value at infinity and use Cauchy's integral around the cut. This expresses the difference as an integral of $1/(x+w)$ over $1\le w\le4$ against a density bounded by $e^{j\alpha}/\pi$. The end circles vanish by boundedness. Zero mass and the storage constraint give (1).

Conversely the inverse rectangle map followed by $z\mapsto w/(z+w)$ is regular up to the vertical sides, including the point corresponding to infinity. Reflection across both vertical sides and the bottom gives an even $2\pi$-periodic function holomorphic for $|\Im\theta|<\alpha$. At the reflected bottom corners the inverse has an analytic quadratic expansion in the local angle. There are no poles in the open strip. At $w=1,4$ the kernel can have a double pole at an upper corner, so the contour shift is strictly inside the strip. Compactness modulo the period gives a common bound on $|\Im\theta|\le\beta$ for the whole closed range of $w$. Shift the Fourier contours to $\pm i\beta$ and truncate the cosine series. Since $\cos(j\theta)=T_j(1-2Y)$, this proves the second estimate.

## 3. The odd space and its conditioning

Write $\mathcal P_M$ for polynomials in $Y=s^2$ of degree $\le M$ and
$$
 {\cal L}_n=\{s W_n(Y)P(X(Y)):\deg P<n\},\qquad
 W_n(Y)=U(Y)\Big/\prod_{i=1}^n(1+X(Y)/w_i).
$$
This is precisely the span of the $n$ loss kernels by partial fractions. Put
$$
 {\cal V}_{M,n}=\mathcal P_M+{\cal L}_n,\qquad
 {\cal E}_{M,l}=\mathcal P_M+\operatorname{span}\{s,s^3,\ldots,s^{2l-1}\}.
$$
All norms below are uniform on $[0,1]$ unless specified. Take $M\asymp n^2$ throughout. Constants may depend on the two bounds in this comparison, never on the grid.

**Ordinary coefficients.** For $1\le l\le 2n$, $v\in\mathcal E_{M,l}$, and $j<l$, the coefficient at $s^{2j+1}$ obeys
$$
 |v_{2j+1}|\le e^{C n} n^{2j}\|v\|_\infty .
 \tag{2}
$$
Indeed let $a=2j+1$ and $b$ run over all other exponents. The Cauchy determinant for the $L^2(ds)$ Gram matrix with entries $1/(a+b+1)$ gives the reciprocal distance of $s^a$ to the other monomials as
$$
 \sqrt{2a+1}\prod_{b\ne a}\frac{a+b+1}{|a-b|}.
$$
Divide the determinant for the other monomials by that for the full list and take a square root. This bounds the coefficient for norm one. The factors for $b\le 8n$ give at most $e^{Cn}$ since each positive integer distance occurs at most twice and $\prod_{m=1}^{8n}(C n/m)^2\le e^{C'n}$ with sufficiently large $C$. For larger $b$ only even powers remain. The sum of the logs is bounded by
$$
 (2a+1)\sum_{8n<b\le2M,\ b\ {\rm even}}\frac1b
     +O\left(\sum_{b>8n}\frac{(a+1)^2}{b^2}\right)
 \le (a+1/2)\log n + O(n).
$$
Absorbing the fixed power of $n$ gives (2).

**Analytic estimates.** Let $H(Y)=W_n(Y)P(X(Y))$ and let $b_j$ denote its Taylor coefficients at zero. The first $n$ coefficients can be prescribed arbitrarily and determine $P$ uniquely. With $L=\max_{j<n}|b_j|$,
$$
 \max_{i<n}|[x^i]P| + \sup_{Y\in{\cal U}}|H(Y)| \le e^{Cn}L
 \tag{3}
$$
on a fixed neighborhood $\mathcal U$ of $[0,1]$, independent of the grid. In fact $W_n$ and its reciprocal are bounded by $e^{Cn}$ there after shrinking the neighborhood. Truncate
$\sum_{j<n} b_j\,Y(x)^j/W_n(Y(x))$
at order $n-1$ using the local analytic inverse $Y(x)$ of $X$. Cauchy's estimate on a fixed small circle proves the coefficient bound, and evaluation proves (3).

For $n\le m\le 2n$ let $H_{<m}$ be its Taylor polynomial of degrees below $m$. On a smaller fixed neighborhood,
$$
 H-H_{<m}=Y^m R_m(Y),\qquad \sup |R_m|\le e^{Cn} L.
$$
Use a fixed small disk for the Taylor remainder and the direct quotient outside a smaller disk. Thus
$$
 {\rm dist}\big(s(H-H_{<m}),\mathcal P_M\big)
 \le e^{Cn} L n^{-2m}.
 \tag{4}
$$
To see this, the even periodic extension in $\theta$ is
$|\sin(\theta/2)|^{2m+1}R_m(\sin^2(\theta/2))$.
It has $2m$ continuous derivatives across the joins. On either analytic branch its derivative of order $2m$ is bounded by $e^{Cn}L(2m)!\,C^{2m}$ by a fixed-radius Cauchy estimate. After $2m$ integrations by parts the absolute Fourier tail beyond $M$ is bounded by $e^{Cn} L (2m)!\,C^{2m}M^{1-2m}$. This gives (4), with the factor $M$ absorbed.

**Mixed coefficients.** If $v=p+sH\in\mathcal V_{M,n}$ with $p\in\mathcal P_M$, (4) at $m=2n$ gives an element of $\mathcal E_{M,2n}$ with odd coefficients $b_0,\ldots,b_{2n-1}$ and norm at most $\|v\|_\infty+e^{Cn}L n^{-4n}$. Apply (2) to its first $n$ odd terms. This gives
$$
 L\le e^{C'n}n^{2n}(\|v\|_\infty+e^{Cn}L n^{-4n}).
$$
Absorb the last term for large $n$. In particular for $\|v\|_\infty\le 3$ one has
$$
 L\le e^{Cn}n^{2n},\qquad
 \|p\|_\infty+\max_{i<n}|[x^i]P|\le e^{O(n\log n)} .
 \tag{5}
$$
This use of extra Taylor terms avoids assuming that separation of even and odd parts on the positive half-interval is uniformly well-conditioned.

## 4. Comparing the two experiments

For a subspace $V$ containing the constants set $d(g,V)=2\inf_{v\in V}\|g-v\|_\infty$. This equals the supremum against zero-mass measures of norm at most two annihilating $V$, by Hahn–Banach and the measure representation of continuous linear functionals. We identify $r$ and $s$ measures by the homeomorphism above. For $\|g\|_\infty\le1$ we may take best approximants of norm at most two since the spaces are finite dimensional and contain zero.

Fix $0<\epsilon<1/2$, take $l_-=\lfloor(1-\epsilon)n\rfloor$ and $l_+=\lceil(1+\epsilon)n\rceil$. We claim
$$
 d(g,\mathcal E_{M,l_+})-o(1)
 \le d(g,\mathcal V_{M,n})
 \le d(g,\mathcal E_{M,l_-})+o(1).
 \tag{6}
$$
Indeed a bounded mixed approximant can be replaced by one in the larger ordinary space by taking $m=l_+$ in (4) and using (5), at cost at most $e^{Cn} n^{2n-2l_+}$. In the reverse construction, take a best approximant in the smaller ordinary space. Match its odd coefficients with $sH$ through $j=n-1$, padding by zeros. Now (2) gives $L\le e^{Cn} n^{2l_-}$. Replace the odd polynomial by $sH$ and subtract a degree-$M$ even approximation of its surplus using (4) at $m=n$. The cost is at most $e^{Cn}n^{2l_--2n}$. Both errors vanish uniformly.

Set $g(s)=e^{-\tau n^3 r(s)}$ and $M_\pm=\lfloor(1\pm\epsilon)n^2/\alpha\rfloor$. Then
$$
 d(g,\mathcal V_{M_+,n})\le D_n(\tau n^3;\Omega)
 \le d(g,\mathcal V_{M_-,n})+o(1).
 \tag{7}
$$
For the first inequality take a measure annihilating the mixed space. It kills the loss data exactly and meets the storage bound for all large $n$ by §2 with $\alpha/(1+\epsilon)<\beta<\alpha$.

For the second, integrate a best mixed approximant in the smaller space against any admissible difference. The cosine coefficients of its even polynomial $p$ have magnitude at most $2\|p\|_\infty$. By (1) and (5) its integral is bounded by
$C M_- \exp(O(n\log n)-\epsilon n^2)$.
The other part equals $rP(x)/\prod_i(1+x/w_i)$. In its expansion in loss kernels the coefficient for $i$ equals
$$
 \frac{\sqrt{w_i}\,P(-w_i)}{\prod_{j\ne i}(1-w_i/w_j)}.
$$
The separation assumption gives $|w_i-w_j|\ge1/n$, so the denominator has magnitude at least $(4n)^{1-n}$. By (5) each coefficient costs at most $\exp(O(n\log n))$. The loss error times their sum tends to zero. Pairing the approximation error with a measure of norm at most two proves (7). This is the only use of the quantitative spacing of the samples.

## 5. Limit

Uniformly for $s\in[0,1]$, $g(s)=e^{-\tau n^3\lambda s}+o(1)$. This follows by using $r(s)=\lambda s+O(s^3)$ near zero and $r(s)\ge c_0 s$ everywhere for some $c_0>0$, or directly bounding the error by $C\tau n^3s^3e^{-c_0\tau n^3s}$ after reducing $c_0$. Distances change by at most twice that error in norm.

The exact-moment result of Zhang and Cui, reproduced below, gives
$d(e^{-t s},\mathcal E_{M,l})\to F(u)$ if $M,l\to\infty$ and $t/(4Ml)\to u>0$.
Consequently (6) and (7) bound the limiting inferior over all placements from below by $F(\tau\lambda\alpha/[4(1+\epsilon)^2])$, and the limiting superior from above by $F(\tau\lambda\alpha/[4(1-\epsilon)^2])$. Continuity and $\lambda\alpha/4=B/2$ finish the proof. The grid can vary at every $n$.

## 6. Verification of the exact-moment input

Here is an independent write-up of the argument of [Zhang and Cui, §§3–5](https://github.com/DelicateNorman/rheology-prediction-horizon/blob/c37691ab2410919d103529bd4188c32624000c64/proof.md). For a finite set $I$ of positive integers let $M_I(t)$ be the same modulus with exact vanishing moments in $I$, including the mass condition separately. Put $H_I=2\sum_{j\in I}1/j$. These moduli are $2/e$-Lipschitz in log time, by the derivative of the kernel.

In the coordinate $y=-\log s$ convolve a feasible difference first with a smooth probability density $h$ supported inside $(0,b)$, $b>0$. This costs at most $2b/e$ in the objective. For $I'\supset I\supset\{1,\ldots,J\}$ convolve further by the signed kernels $2j e^{-jy}\mathbf1_{y>0}\,dy-\delta_0$ for $j\in I'\setminus I$. Their Laplace transforms $(j-z)/(j+z)$ preserve mass and impose the additional zeros. The atom at infinity stays fixed.

After removing a translation by $\Delta=H_{I'}-H_I$, the total smoothing kernel differs from $h$ by $o_J(1)$ in $L^1$, uniformly over the sets for fixed $h$. Indeed the residual Fourier multiplier is
$$
 m(u)=\exp\left(2i\sum_{j\in I'\setminus I}(u/j-\arctan(u/j))\right).
$$
Both $|m-1|$ and $|m'|$ are bounded by $C(|u|^3+u^2)\sum_{j>J}j^{-3}$. Multiplication by the rapidly decreasing Fourier transform of $h$ gives convergence of the difference and its derivative in $L^2$. Apply Plancherel and Cauchy–Schwarz with weight $(1+y^2)^{-1}$. The unshifted convolution is supported in the physical half-line. Its output has norm at most $2+o_J(1)$, so rescale if needed. Translation by $\Delta$ exactly offsets multiplying time by $e^\Delta$. Hence
$$
 M_{I'}(u e^{H_{I'}})\ge M_I(u e^{H_I})-2b/e-o_J(1).
$$
The suprema of $M_I(u e^{H_I})$ over finite sets containing $1,\ldots,J$ decrease to a limit. Any sequence of sets with growing initial segment has that same limit. For the lower bound fix a finite near-maximizer for each $J$, eventually contained in the sequence, and use the inequality, first sending $J$ to infinity and then $b$ to zero. The upper bound follows from the suprema.

For the first $k$ powers $H_I=2\log k+2\gamma+o(1)$. For even powers through $2M$ and odd powers through $2l-1$ it is $\log(4Ml)+2\gamma+o(1)$ by the harmonic sum formula. The log-time Lipschitz bound proves both convergence to the same reference curve at the indicated scales and continuity, as used in §5.
