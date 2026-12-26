# Selecting a vacuum from mixed time readings at finite marker order

**PC-141 · YM-E10 · Conditional partial result.** Which spectral inequalities can one certify in a specified phase using finitely many mixed readings? We give a matrix enclosure with an observable lower bound on the weight of the region used, even for selection at a point of zero probability. We also determine the minimax order for a single spectral test in a bounded transfer model. A logarithmic loss is necessary under a lower mass bound alone. The loss disappears with a matching upper bound. The lower examples match entire families of time words.

The claims have different scopes. Sections 1–4 apply to a phase hierarchy under explicit hypotheses. Sections 5–7 study a fixed observation model. No uniform field bounds, effective choice of physical phase, or positive Wilson gap are inferred from the abstract examples.

## 1. What needs to be transferred

Use one common limiting hierarchy and a probability measure $\nu$ on a compact metric phase space. The selected point $*$ is in its support. For finite sums of words with distinct ordered times assume translation invariance, continuous phase readings $S_x$ and $S=\int S_x\,d\nu$. Include the empty word. For strict positive times assume the reflected realization
$$
 K_x(A,B;t)=S_x((\theta A)\tau_t B)
 =\langle V_x(A),e^{-tH_x}V_x(B)\rangle,\qquad t\ge0 .
$$
Here $\theta$ reverses order, reflects time, takes the label adjoints and conjugates coefficients. The inner product is linear on the right. Assume $H_x\ge0$ is self-adjoint, with kernel exactly the vacuum line, $V_x(1)=\Omega_x$ normalized and $m_x(B)=S_x(B)=\langle\Omega_x,V_x(B)\rangle$. All word concatenations below have strictly separated times within each monomial. The same label conventions apply to every phase. Translate an entire word or sum to the required half-space before using it in a norm. All fixed Gram entries are integrable by compactness. Mixed entries omit the subscript $x$.

Take $h,t>0$, $0<q<1$ and a finite list of local probes. Use matrix notation with row $i$ and column $j$ for $A_i,A_j$. Define
$$
 D_x(t)=K_x(t)-K_x(t+h),\qquad F_x=D_x(t)-qD_x(0). \tag{1}
$$
Each entry of $F_x$ is the mean of a known word sum. No phase centering needs to be estimated separately. The multiplier $1-e^{-hH_x}$ kills the entire vacuum term in every phase before integrating, even when the means differ. Subtracting a product of mixed means would leave a phase covariance.

Use increasing lists spanning a total set in the selected space. The condition $F_*\preceq0$ on every list is equivalent to
$$
 H_*|_{\Omega_*^\perp}\ge -(\log q)/t .
$$
Indeed the span after applying $(1-e^{-hH_*})^{1/2}$ is dense in the vacuum complement by the kernel condition. The form of the bounded operator $e^{-tH_*}-qI$ on that span extends by continuity, and the spectral theorem gives both implications, including equality. Applying this to a proposed physical space requires totality there or a vacuum and translation preserving unitary identification. This uses the first difference as in [Sun, §2](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/baa3b20dc087e04ab55c3fe997ea138d5de9e262/ym-e10/proof.md).

## 2. Two copies before localization

Let $f$ be a vector of phase means of positive word sums $Y_j$, written as a row. Set $\bar f=\int f\,d\nu$. Two reflected copies at separation $L$ give
$$
 C_L=K(Y,Y;L)-\bar f^*\bar f
 \succeq \int (f-\bar f)^*(f-\bar f)\,d\nu .
$$
The excess decreases in positive order to zero as $L\to\infty$. In each direction it is the integral of the pairing of the vacuum-orthogonal vector with its translated copy. Apply spectral convergence with domination by the corresponding zero-time norm.

Stack the entries of $F$ as $f$. If a region of mass $p>0$ has $\|F_x-F_*\|_{\rm op}\le\omega$ throughout, then
$$
 \|F_*-\bar F\|_{\rm op}\le
 \omega+\sqrt{(1-p)\operatorname{tr}C_L/p}. \tag{2}
$$
For $p<1$ the two conditional means have deviations $a$ and $-pa/(1-p)$ from the full mean. Jensen on the two regions costs at least $p\|a\|_{\rm HS}^2/(1-p)$ in variance. Use the operator norm bound by the Hilbert–Schmidt norm and take $p=1$ directly. The constant for the actual variance is attained for two scalar values. For $G_j=I-e_je_j^*$ with uniform $j$ in dimension $b$, the variance of each unit quadratic form is at most $(b-1)/b^2$ while the total is $1-1/b$. The mean is invertible for $b>1$ and each matrix is singular. Thus separate small variances can miss an entire direction on growing lists.

## 3. How to read marker moments without a product oracle

A marker $Z$ is a fixed positive-time sum with real mean $z(x)$ of modulus at most one, calibrated to zero at the selected phase. Real and imaginary parts can be formed by reflected translates and linear combinations. The designation of the target signature and the scale bounds are inputs. For several markers the following construction appends one at a time.

For a strict sum $U$, translate it to negative times and reflect to a positive sum $P$. Thus $\overline{m_x(P)}=m_x(U)$. Append $Z$ by forming $U'=(\theta P)\tau_T Z$ with $T>0$. Write
$$
 c(Z,s)=K(Z,Z;s)-\int |m_x(Z)|^2\,d\nu .
$$
Then
$$
 \int |m_x(U')-m_x(U)z(x)|\,d\nu
 \le \sqrt{K(P,P;0)c(Z,2T)}. \tag{3}
$$
Project off the vacuum on the right, put the entire translation on that vector, and apply Cauchy–Schwarz first in each phase and then in the phase integral. Only the appended marker needs a tail bound. If $c(Z,s)\le B_Z/s^2$, the cost is at most $\sqrt{K(P,P;0)B_Z}/(2T)$. We use such constants only when supplied. Existence in a particular reconstruction does not make their numerical values known.

Start with the empty word or an entry sum from (1). For each marker translate and reflect the current sum anew. The $L^1$ errors **add**, since multiplication by the next phase mean has norm at most one. Integrating the final word therefore gives any prescribed marker monomial moment of $1$ or of $F$ to the sum of the errors (3), plus the final reading error. An upper endpoint suffices for each measured prefix norm. Choose each gap after the previous prefix is fixed. This yields finite spacings for any positive tolerance with known finite marker bounds, with no rate assumed for the growing prefix and no a priori upper bound on the spacings. Qualitatively $c(Z,s)\to0$ suffices in successive limits.

Every mixed input here is a limiting reading. On a lattice first hold the entire chosen word, all its spacings and the rounding convention fixed, take the inner mesh limit and then the refined volume limit. Only then enlarge a spacing or the list. Adaptive choices refer to earlier limiting readings. No uniform interchange or finite-regulator accuracy is assumed.

## 4. A finite enclosure and a support test

Write all unmarked integrals in this section against $\nu$. Let $y=\sum_j b_j z_j^2$ for finitely many markers with $b_j\ge0$, $\sum b_j\le1$, so $0\le y\le1$. Take a nonnegative polynomial $w$ on $[0,1]$ with $w\le W$ for some $W>0$. Use (3) to enclose
$$
 D=\int w(y),\qquad R=\int y w(y),\qquad N=\int w(y)F_x
$$
from measured moments. Suppose $|D-\widehat D|\le e_D$, $R\le R_+$, $\|N-\widehat N\|_{\rm op}\le e_N$, with $\widehat N$ Hermitian, and $D_-=\widehat D-e_D>0$. Sum absolute coefficient costs. For a matrix one can take the square root of the sum of squared entry error bounds after accounting for Hermitian symmetrization.

For **any** $r>0$,
$$
 \nu(\sqrt y<r)\ \ge\ \max(0,D_- -R_+/r^2)/W. \tag{4}
$$
Indeed the integral of $w$ outside costs at most $R/r^2$. With an anchored estimate $\|F_x-F_*\|_{\rm op}\le L y(x)^{\alpha/2}$ on the support, $0<\alpha\le1$, put $\widehat A=\widehat N/\widehat D$. Then
$$
 \boxed{\ \|F_*-\widehat A\|_{\rm op}
 \le L(R_+/D_-)^{\alpha/2}
       +(e_N+e_D\|\widehat A\|_{\rm op})/D_-=:b.\ } \tag{5}
$$
Average the anchored estimate under $w\,d\nu/D$, apply concavity and use $N-D\widehat A=N-\widehat N+(\widehat D-D)\widehat A$. This avoids dividing by a possibly singular probe Gram matrix. A nonpositive largest eigenvalue of $\widehat A+bI$ certifies that list. A positive largest eigenvalue of $\widehat A-bI$ rules out the proposed bound in (1). In between, the enclosure is inconclusive. If the upper endpoints on increasing total lists have limsup at most zero, every fixed principal submatrix passes by compression. The errors must apply simultaneously to each whole list.

No lower mass constant enters (4)–(5). With exact moments the best ratio $R/D$ for $w=p^2$ of a given polynomial degree is the smallest generalized Rayleigh quotient of the shifted and unshifted moment matrices on the quotient by the null polynomials. A null polynomial vanishes almost everywhere and also has zero shifted norm. For uncertain readings recheck the chosen polynomial by (4)–(5).

For qualitative convergence take a countable separating signature, $b_j=2^{-j}$, the first $n$ terms of $y$ and $w_n=(1-y_n)^n$. The unique common zero is the target. Outside any neighborhood some finite prefix is bounded below by a positive number $\eta$ by compactness. A smaller neighborhood has the full sum below $\eta/2$ by uniform convergence, and has positive mass. Comparing the two powers gives concentration and convergence of every fixed normalized matrix by continuity. This qualitative argument follows [Rubtsov's localization construction](https://github.com/rgbeast/ym-e10/blob/main/selection.tex). It does not provide the modulus for (5). Finite markers that leave different answers at the same zero cannot satisfy the anchored hypothesis.

## 5. A sharp order question for bounded observations

To quantify one missing input to the transfer, fix the following observation model. This is an abstract time-transfer class. It imposes no four-dimensional field or Wilson realization.

* In each phase use two self-adjoint contractions $Z,X$ and a vacuum and generator as in §1. A raw reading is the mixed expectation of one finite time-ordered string of these letters, with $e^{-\Delta H_x}$ between consecutive letters at any strictly positive time intervals $\Delta$, and vacuum at both ends. Assume continuous phase readings. The empty reading is one. The selected phase is in the support, with $z=m_x(Z)=0$ there. Assume $c(Z,s)\le s^{-2}$ for $s\ge1$.
* The target is **one unnormalized spectral test** $f(x)=F_x$ in (1) with $h=t=1,\ q=1/2$ and a single $X$ at time $1/2$. Thus if $C_x(v)=\langle X\Omega_x,e^{-vH_x}X\Omega_x\rangle$, then
$$
 f(x)=\tfrac32 C_x(2)-C_x(3)-\tfrac12 C_x(1).
$$
In particular $|f|\le 3$. Fix $d>0$, $0<\alpha\le1$. Require $|f(x)-f(*)|\le |z(x)|^\alpha$ on the support. Write $M(r)=\nu(|z|\le r)$ for $0<r\le1$. The two classes are
$$
 \mathcal L:\quad M(r)\ge r^d/4,\qquad
 \mathcal R:\quad r^d/4\le M(r)\le 2\cdot4^d r^d .
$$
* Each query contains at most $n$ occurrences of $Z$, with arbitrarily many $X$ and arbitrary finite spacings. Its answer has adversarial absolute error at most $\epsilon$ **per raw string**. Algorithms use any finite number of such queries, possibly adaptive. There is no oracle for a rescaled polynomial or for a conditional reading. Costs are marker order and per-string precision, not total length, number of queries or elapsed time.

**Theorem.** Write $m=\min(n,\lceil\log_2(1/\epsilon)\rceil)$ with $m=n$ for exact readings. As $m\to\infty$ the minimax absolute error of deterministic recovery of $f(*)$ is
$$
 \boxed{\quad
 \mathcal L:\ \Theta_{d,\alpha}((\log m/m)^\alpha),\qquad
 \mathcal R:\ \Theta_{d,\alpha}(m^{-\alpha}).
 \quad} \tag{6}
$$
The risk is the infimum over algorithms of the supremum over hierarchies and permitted reading errors. In both lower bounds the target point has probability zero. The two models share the entire marker law and give **opposite verdicts** at the selected phase on the threshold $\log 2$. Even granting the full marker law for free does not improve these orders. The rates concern estimating the test value. No rate for estimating the full gap is claimed.

## 6. Upper bounds

For every integer $0\le k\le n$ obtain $\int z^k$ and $\int z^k f$ by appending $k$ markers to the empty string and to each of the three strings for $C$. Every reflected prefix norm is at most one since each factor is a contraction. In (3) take all gaps at least $n\,2^m$. Then the train error per raw monomial is at most $2^{-m}$, including when the readings are exact. Since $\epsilon\le2^{1-m}$, both types of moment cost at most $9\cdot 2^{-m}$ including the three coefficients. No prefix queries are needed in this class. The same estimate holds for the complex absolute error of a reading, taking the real part at the end.

For a weight written as a polynomial in $z$, denote the sum of absolute coefficients by $|w|_1$. With degree at most $n$, $|w|_1\le 2^{m/2}$ and $D\ge c m^{-d}$, the reading error in the ratio is $O_d(m^d 2^{-m/2})$ for fixed $c=c(d,\alpha)>0$. Indeed, both integrals cost at most $9\cdot2^{-m/2}$ and the true ratio is bounded by 3. It remains to bound the exact weighted mean of $|z|^\alpha$.

**Lower mass only.** Set $\ell=\lfloor m/16\rfloor$ and $a=(d+3)\log(\ell)/\ell$. Work at sufficiently large $m$ so $0<a\le1/2$. With $T_\ell$ the first-kind Chebyshev polynomial, take
$$
 w(z^2)=\left[
 \frac{T_\ell((1+a^2-2z^2)/(1-a^2))}
      {T_\ell((1+a^2)/(1-a^2))}
 \right]^2.
$$
It lies in $[0,1]$. On $|z|\ge a$ its value is at most $4e^{-4\ell a}$ since the denominator is $\cosh(2\ell\,\operatorname{artanh} a)$. On $|z|\le1/\ell$ it is bounded below by $e^{-6}/4$. Indeed on $[0,a]$ the inverse hyperbolic cosine of the argument is $2\operatorname{arsinh}\sqrt{(a^2-z^2)/(1-a^2)}$. Its drop from zero-coordinate value is at most $3|z|$ by the Lipschitz bound on $\operatorname{arsinh}$. Thus $D\ge c\ell^{-d}$ and the bias costs at most $a^\alpha+4e^{-4\ell a}/D$. The degree is $4\ell$. The inner argument has coefficient sum at most $13/3$. The Chebyshev recurrence gives $|T_\ell(\mathrm{argument})|_1\le 10^\ell$ by induction, so $|w|_1\le10^{2\ell}\le 2^{m/2}$.

**Two mass bounds.** Choose a fixed integer $s>(d+\alpha)/2$, $\ell=\lfloor m/(16s)\rfloor$. Take the continuous value at zero in
$$
 w(z^2)=\left[\frac{1-T_\ell(1-2z^2)}{2\ell^2z^2}\right]^s
       =\left[\frac{\sin(\ell\arcsin z)}{\ell z}\right]^{2s}.
$$
The degree is $2s(\ell-1)$ and $|w|_1\le 7^{\ell s}$ by the same recurrence, cancelling the zero constant coefficient before dividing. On $|z|\le1/(2\ell)$ the weight is at least $(2/\pi)^{2s}$ because $\ell\arcsin |z|\le\pi/4$. Everywhere it is at most $\min(1,(\ell|z|)^{-2s})$. Hence $D\ge c\ell^{-d}$. The contribution to the unnormalized error inside $|z|\le1/\ell$ is at most $\ell^{-\alpha} D$. On the successive shells $2^j/\ell<|z|\le2^{j+1}/\ell$ it is at most
$$
 C_{d,\alpha}\ell^{-d-\alpha}2^{j(d+\alpha-2s)} .
$$
The upper mass bound also holds trivially for radii above one. Sum the geometric series and divide by $D$. This proves both upper orders. The construction queries only individual raw strings.

## 7. Matching lower bounds for the entire observation model

Put $A=1/2$. We build symmetric laws on $[-A,A]$ with coordinate $z$. Set $k=\lfloor m/2\rfloor\ge1$ and choose $0<u<1/4$. The inner part of the law has mass $p=u^d/4$, with radius distribution
$\Pr(|z|\le r\mid\text{inner})=(2r/u)^d$ up to $u/2$. Use symmetric signs. Write $\sigma$ for this inner measure including its mass. The point zero is in its support and has no atom.

**Cancellation.** Take the $k+1$ extrema of the degree-$k$ Chebyshev polynomial mapped to $[u^2,A^2]$, listed as $y_0<\cdots<y_k$. Write $L_i$ for their Lagrange basis and
$$
 b_i=\int L_i(z^2)\,d\sigma(z).
$$
For $y<u^2$ the signs of $L_i(y)$ are $(-1)^i$ by counting factors. Interpolating the alternating values therefore gives
$$
 \sum |b_i|
 =\int T_k\left(\frac{A^2+u^2-2z^2}{A^2-u^2}\right)d\sigma(z)
 \le p\cosh(2k\,\operatorname{artanh}(u/A))\le p e^{6ku}. \tag{7}
$$
The last step uses $u/A<1/2$. Give the radii $\sqrt{y_i}$ masses $|b_i|$ with symmetric signs of the coordinate. Define a switch $\xi$ equal to $+1$ in the inner part, $-\operatorname{sign}(b_i)$ on the corresponding pair of nodes and zero on filler radii to be specified. Then
$$
 \int z^j\xi(z)\,d\nu(z)=0\qquad(0\le j\le m). \tag{8}
$$
Odd powers cancel by symmetry. For $j=2v$ this is interpolation of $y^v$ with $v\le k$.

**Laws.** In $\mathcal L$ take $u=d\log m/(12m)$. For large $m$ the bound in (7) is at most $p m^{d/4}=o(1)$. Put all remaining probability at radius $3u/4$. The core alone supplies the lower bound up to $u$. Above $u$ the core and filler together suffice.

In $\mathcal R$ take $u=1/(32m)$. Now $\sum|b_i|\le2p$ and the remaining mass is at least $1/4$. To distribute that remainder take an auxiliary variable with $\Pr(Y\le r)=r^d$ on $[0,1]$. Map $H=\max(u,Y)$ to one radius per doubling interval $[b,\min(2b,1)]$, starting at $b=u$, assigning shared endpoints once and stopping at 1. Choose each radius strictly between $b/2$ and $\min(b,A)$, avoiding the finitely many nodes. This is possible since $b<1$. Then $H/4\le R_{\rm fill}\le H$ and $R_{\rm fill}>u/2$. Use its symmetric law for the remainder. For $r\ge u$ the filler gives at least $r^d/4$, and below $u$ the core suffices. The filler contributes at most $(4r)^d$. Core plus nodes contribute at most $3(2r)^d/4$ for $r\ge u/2$, and at most $(2r)^d/4$ below it. Thus the required upper bound holds. In both constructions the finitely many exterior radii are isolated from the core.

**Realization and indistinguishability.** Take the compact support as phase space. In each phase use a two-dimensional Hilbert space, vacuum the first basis vector, $Z=zI$, $X$ the swap and
$$
 e^{-H_z^\pm}=\operatorname{diag}(1,\lambda_z^\pm),\qquad
 \lambda_z^\pm=\tfrac12\pm a_0\xi(z),\qquad a_0=u^\alpha/8 .
$$
The vacuum is unique in each phase, $X$ reaches the excitation, $Z$ separates phases and its centered tail vanishes. Strict words satisfy the reflected realization by the self-adjoint factors and time reversal. Phase readings are continuous on this support. The defect is
$$
 f^\pm(z)=\lambda_z^\pm(1-\lambda_z^\pm)(\lambda_z^\pm-1/2).
$$
It is constant in the core. Elsewhere the difference from its core value is at most $a_0/2\le |z|^\alpha$. At zero the two defects differ by $2a_0(1/4-a_0^2)$ and have opposite signs. The selected one-excitation energies lie on opposite sides of $\log 2$.

For an arbitrary raw string with $j$ marker letters, pull out $z^j$ in the phase. The rest is a function $g$ of $\lambda$ bounded by one, with all time intervals retained. Subtracting the two assignments gives
$$
 z^j\xi(z)[g(1/2+a_0)-g(1/2-a_0)] .
$$
Thus the mixed readings agree exactly up to $j=m$, for every placement and number of the probe letters. For $m<j\le n$ the difference is at most $2 A^j\le 2^{-m}\le\epsilon$ since this case requires the precision cutoff. The midpoint answers work for every query in both models, including adaptive choices. The common transcript forces absolute error at least half the target separation on one of the models. This proves (6).

The examples also show why qualitative support alone cannot give uniform recovery at any finite order. Keep $u$ fixed, use the same core distribution with sufficiently small total mass to make (7) affordable, and put the remainder at $3u/4$. The anchored modulus survives while the target separation stays fixed. This last statement drops the quantitative lower mass hypothesis.

## 8. Why a fixed-test guarantee may fail when the spectral test changes

This application concerns **positive localization in the marker**, with the time probe fixed as in [#6396, part 2](https://github.com/DTitovAI/physics-commons-research/blob/a52f43490fed144f90c3a9fafe848a8954d0ee16/pc-141-ym-e5-short-time/2-comparison.md). It has a separate accuracy model from (6). Consider weakly continuous probability measures $\mu_x$ on $[0,\infty)$ describing normalized energy weights, for example after absorbing a fixed time damping and normalizing. Write $\rho_N$ for any probability weights on the phases tending weakly to $\delta_*$. For fixed $h,b>0$ put
$$
 Q_N=\int T_N(2e^{h(b-E)/N}-1)^2\,d\mu_x(E)\,d\rho_N(x).
$$

**Low-energy leakage.** The following two statements are equivalent, also along any given unbounded subsequence.

1. $\limsup N^{-1/2}\log(1+Q_N)<4\sqrt{hb}$.
2. For some $0<a<b$ and $\eta>0$, $\int\mu_x([0,a])\,d\rho_N(x)\le e^{-\eta\sqrt N}$ eventually.

For $0\le E\le b$ the kernel decreases with energy and at every fixed such energy its logarithm divided by $\sqrt N$ tends to $4\sqrt{h(b-E)}$. This follows by writing the polynomial as a hyperbolic cosine and using $\operatorname{arcosh}(1+s)\sim\sqrt{2s}$. Above $b$ the square is at most one. For necessity choose $a$ small enough that the exponent at $a$ still exceeds the limsup, and bound the integral below on $[0,a]$. For sufficiency split there and use the maximum kernel on each side. Weak convergence then gives $\mu_*([0,a))=0$ by testing continuous functions supported below $a$. This is a conclusion about the selected probe. Identifying its lower edge with a bound on the full physical spectrum would require further field input.

**An exact cost.** Let the phase label $z$ have the arcsine law on $[-1,1]$ with target zero and let
$$
 \mu_z=(1-z^2)\delta_{2b}+z^2\,\sigma_0 ,
$$
where $\sigma_0$ is uniform on $[0,b/2]$. Use weights proportional to $|p(z)|^2$, $\deg p\le l$. The minimum possible weighted average of $z^2$ is exactly
$$
 R_l=\sin^2\left(\frac{\pi}{4(\lfloor l/2\rfloor+1)}\right). \tag{9}
$$
To see this, $y=z^2$ has the shifted arcsine law. For $s=\lfloor l/2\rfloor$, multiplication by $y$ compressed to polynomials through degree $s$ has the $s+1$ roots of $T_{s+1}(2y-1)$ as eigenvalues. At each root $r$, divide that orthogonal polynomial by $y-r$ to obtain the eigenvector. Orthogonality follows by substituting $2y-1=\cos v$ with uniform $v$ on $[0,\pi]$. The smallest root gives (9) for even polynomials in $z$. For the odd part $zq(y)$ the ratio is $\int y^2|q|^2/\int y|q|^2\ge\int y|q|^2/\int |q|^2$ by Cauchy–Schwarz. The parts are orthogonal for both forms. Squared filters can therefore attain (9), and mixing such filters cannot improve it.

For $l=l_N\to\infty$ take these minimizing weights. They concentrate at zero by (9). If $\log(l_N+1)/\sqrt N\to\beta$ then
$$
 \lim N^{-1/2}\log(1+Q_N)=\max(0,4\sqrt{hb}-2\beta). \tag{10}
$$
Indeed the high-energy contribution is bounded by one. The integral against $\sigma_0$ has exponent $4\sqrt{hb}$ by restriction to $[0,a]$ and then $a\downarrow0$. Its coefficient is $R_{l_N}$. This also gives the optimal exponent among the stated filters. Polynomial growth of $l_N$ loses the entire strict improvement, even though the target alone has edge $2b$. This example is about positive weights. In this particular law a signed weight $3-4z^2$ has integral one and annihilates $z^2$ exactly. Such cancellation needs independent justification. Replace the low-energy fraction $z^2$ in the model by $(1+8z^4)/9$, adjusting the high-energy fraction to its complement. The same signed weight now annihilates the low part even though its selected fraction is $1/9$, since $\int(3-4z^2)z^4=-1/8$. A positive answer from that signed extrapolation alone would be spurious.
