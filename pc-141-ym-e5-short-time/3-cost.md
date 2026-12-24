# YM-E5 · Part 3. Exact cost of positive spectral tests on a short time interval

This note treats one precision question within the third part. It applies to the exact positive energy law in [part 1](1-edge.md). The edge $D$ may be zero. All times in this note are **total** time separations. The factor of two matters.

## 1. A precise quantity

Fix $0<a<b<\infty$. A real finite signed measure $\sigma$ on $[a,b]$ encodes a combination of point readings. Require
$$
 u(E)=\int_a^b e^{-sE}d\sigma(s)\ge0\quad(E\ge0),\qquad u(0)=1 .
$$
For a finite sum the cost $A=\|\sigma\|_{\rm TV}$ is the sum of the absolute coefficients after merging equal times. A pointwise absolute error of size $\delta F(a)$ costs at most $\delta A F(a)$ on a combination. This bound is attained as a supremum for arbitrary bounded errors without physical constraints on their signs. More informed noise models need separate analysis. Put
$$
 \Phi(A)=\inf_{\|\sigma\|_{\rm TV}\le A}\frac{\int_a^b F(s)d\sigma(s)}{F(a)}
 =\inf_{\|\sigma\|_{\rm TV}\le A}\frac{\int_D^\infty u(E)w(E)\,dE}{F(a)}
 \qquad(A\ge1),
$$
imposing both requirements above. The equality uses $|u(E)|\le A e^{-aE}$ and finite $F(a)$. One point at $a$ is admissible. Define the complete elliptic integral with **modulus** $k$ (parameter $k^2$),
$$
 \mathcal K(k)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-k^2\sin^2\theta}}.
$$

**Claim.** For the whole class in (3) of part 1, where $D$ is the edge of the observed law,
$$
 \boxed{\displaystyle
 \lim_{A\to\infty}\frac{-\log\Phi(A)}{\sqrt{\log A}}
       =2\sqrt{\frac{bD}{\mathcal K(a/b)}}.}                                \tag{1}
$$
The same limit holds for finite sums alone. The optimality assertion is restricted to these nonnegative-response linear tests. The proof below builds the witnesses from finite sums and bounds even continuum combinations from the other side. We use the classical rational approximation setting for the Cauchy kernel, compare [Moussa](https://arxiv.org/abs/1909.06911). All asymptotics used here are derived below or in part 1.

## 2. A family of time grids

For an interval $[a,b]$ as above let $\nu$ be the probability
$$
 d\nu(v)=\frac{C\,dv}{\sqrt{(v^2-a^2)(b^2-v^2)}}.
$$
Let $\mu=\int v\,d\nu(v)$ and $G(s,v)=\log|(s+v)/(s-v)|$. Then
$$
 U(s)=\int G(s,v)d\nu(v)=V\quad(a\le s\le b),\qquad
 V=\frac{\pi C}{b}\mathcal K(a/b),\qquad \mu=\frac{\pi C}{2}.                  \tag{2}
$$
Indeed the first moment follows by $y=v^2$. The mass of any interval of length $\ell$ is at most $C_1\sqrt\ell$, by integrating the inverse square-root endpoint bounds. Hence the logarithmic singularity is uniformly integrable and $U$ is continuous. For $0<s<a$, differentiation and $y=v^2$ give
$$
 U'(s)=C\int_{a^2}^{b^2}\frac{dy}{(y-s^2)\sqrt{(y-a^2)(b^2-y)}}
      =\frac{\pi C}{\sqrt{(a^2-s^2)(b^2-s^2)}} .
$$
The last integral follows by setting $y=a^2+(b^2-a^2)\sin^2\theta$, then using $\tan\theta$. Integrating from $0$ to $a$ gives the formula for $V$. Inside the interval, the principal value of the same derivative integral is zero. In the tangent variable it is proportional to the principal value of $1/(t^2-c^2)$ on $(0,\infty)$ for $c>0$, which vanishes by its logarithmic primitive. The differentiation inside is valid by subtracting the density at $s$ in a symmetric neighborhood before differentiating the logarithm, or by taking the smooth interior Hilbert transform. Smooth coordinate changes with nonzero derivative preserve this principal value. This proves (2).

Let $v_i$ be the ordered midpoint quantiles of $\nu$ at $(i-1/2)/n$, and set
$$
 B_n(s)=\prod_{i=1}^n\frac{s-v_i}{s+v_i}.
$$
Two estimates needed in opposite directions are
$$
 \sup_{s\in[a,b]}|B_n(s)|\le e^{-nV+o(n)},\qquad
 \max_i\prod_{j\ne i}\frac{v_i+v_j}{|v_i-v_j|}\le e^{nV+o(n)}.                 \tag{3}
$$
For a fixed cutoff $L$ the kernel $\min(G,L)$ is continuous on the compact square. Quantile averages converge uniformly in $s$ by uniform continuity. The continuum tail above $L$ is uniformly $O(e^{-L/2})$ by integrating the level set bound for $|s-v|\le2b e^{-l}$ over $l\ge L$. This gives the first estimate without any upper bound on the discrete singularity. For the second, remove the diagonal. The quantiles satisfy
$|i-j|/n\le C_1\sqrt{|v_i-v_j|}$. The number of other nodes with $G(v_i,v_j)>l$ is at most $2n C_1\sqrt{2b}\,e^{-l/2}$. Thus the omitted discrete tails have the same uniform bound after dividing by $n$. Taking $n\to\infty$ and then $L\to\infty$ proves (3). Also $\sum_i v_i=n\mu+o(n)$.

## 3. A lower bound on the reading for every allowed combination

Use the orthonormal functions $f_j$ of part 1 with parameters $v_1,\ldots,v_n$, and $\mathsf P_n$ the orthogonal projection onto their span in $L^2(0,\infty)$. For any $s\in[a,b]$ not equal to a node,
$$
 (I-\mathsf P_n)e^{-s x}=\frac{B_n(s)}{\sqrt{2s}} f^{(s)}_{n+1}(x),               \tag{4}
$$
where the last basis vector appends the parameter $s$. Indeed the residual is one dimensional and its coefficient is the Laplace transform of that last normalized function at $s$. For a node the residual is zero. Identity (4) extends to negative $x$ by the finite exponential representations.

For fixed $d>D$, part 1 gives uniformly also in the appended parameter
$$
 |f_j(-d)|\le \sqrt{2b}\exp\left(bd+2\sqrt{2d\sum_{i\le n}v_i}\right),
 \qquad j\le n+1.
$$
A different bound holds on the positive half-line, $\|f_j\|_\infty\le C_2\sqrt{j}$. To see it take the Laplace transform of the derivative. Write $B_{j-1}$ for the first $j-1$ factors. The result divided by $\sqrt{2v_j}$ is
$$
 \left(\frac{z}{z+v_j}-1\right) B_{j-1}(z)+B_{j-1}(z)-1 .
$$
On the imaginary axis each factor is unimodular. Telescoping the last difference uses at most $j-1$ terms with moduli $2v_i/|z+v_i|$, uniformly bounded in $L^2$ there for $a\le v_i\le b$. Plancherel gives $\|f_j'\|_2=O(j)$. Integrating the derivative of $|f_j|^2$ from $x$ to infinity gives the asserted bound since $\|f_j\|_2=1$.

Consider $U_d(x)=u(d+x)$ on the half-line, with its entire extension. The residual at $-d$ is bounded by integrating (4) against $e^{-sd}d\sigma(s)$. All estimates are uniform in $s$ including arbitrarily close nodes. Since $U_d(-d)=1$, (3) gives
$$
 1\le |(\mathsf P_n U_d)(-d)|+
 C_3 A\exp[-nV+o(n)+2\sqrt{2d\textstyle\sum v_i}].
$$
The projection term is at most
$$
 C_4 n^{3/2}\exp(2\sqrt{2d\textstyle\sum v_i})\int_0^\infty U_d(x)\,dx
 \le C_5(d)n^{3/2}\exp(2\sqrt{2d\textstyle\sum v_i})\int u(E)w(E)\,dE .
$$
Here positivity of the entire response on the energy ray and $w(E)\ge c_{d-D}>0$ for $E\ge d$ are essential. The constants do not depend on $\sigma$. For $n=\lceil(1+\delta)\log A/V\rceil$ with fixed $\delta>0$, the residual tends to zero. This proves
$$
 \limsup_{A\to\infty}\frac{-\log\Phi(A)}{\sqrt{\log A}}
 \le 2\sqrt{2d(1+\delta)\mu/V}.
$$
First let $\delta\downarrow0$ and then $d\downarrow D$. By (2) the result is the right side of (1). In particular the limit at $D=0$ is zero, since $\Phi(A)\le1$. The same argument using a sufficiently large $n$ gives $\Phi(A)>0$ for every finite $A$.

## 4. A construction attaining the exponent

For $D>0$ fix $0<\epsilon<a/2$. Use (2) and (3) on the **half-time** interval
$$
 [a',b']=[a/2-\epsilon,b/2-\epsilon].
$$
Write the corresponding data $v_i',V',\mu'$ and take the last orthonormal function $f_n$ for this new array. On the entire energy axis form
$$
 u_n(E)=\left(\frac{e^{-\epsilon E} f_n(E-D)}{f_n(-D)}\right)^2 .
$$
This is nonnegative and has value one at zero. It is a finite combination of exponentials at times $2\epsilon+v_i'+v_j'\in[a,b]$. By the upper growth bound on $w$ from part 1 and $\|f_n\|_2=1$,
$$
 \int_D^\infty u_n w\le C_\epsilon / f_n(-D)^2,\qquad
 \log f_n(-D)=2\sqrt{2D\sum_i v_i'}+O(\log n).                               \tag{5}
$$
For clarity, the coefficient of $e^{-v_i' x}$ in $f_n(x)$ is the residue of its Laplace transform at $-v_i'$. For $i=n$ its absolute value is $\sqrt{2v_n'}$ times the product in (3) at $i$. For $i<n$ it is that same prefactor times the product at $i$ times $2v_i'/(v_i'+v_n')$. Hence the sum of absolute coefficients is at most $\exp(nV'+o(n))$. Shifting $x$ by $D$ costs at most $e^{b'D}$, division by $f_n(-D)$ costs at most a constant by (5), and squaring gives variation at most $\exp(2nV'+o(n))$.

Take $n=\lfloor (1-\delta)\log A/(2V')\rfloor$, $0<\delta<1$. For all sufficiently large $A$ the witness fits the budget, so
$$
 \liminf_{A\to\infty}\frac{-\log\Phi(A)}{\sqrt{\log A}}
 \ge 4\sqrt{D(1-\delta)\mu'/V'} .
$$
Letting $\delta,\epsilon\downarrow0$ gives $2\sqrt{bD/\mathcal K(a/b)}$ by (2). This matches the upper bound on the exponent, including the factor from doubling the times. The construction uses $D$ in proving optimality. A probe targeting any known trial value $d\le D$ uses $d$ in its place and gives the corresponding lower bound on the exponent. The simpler [test of part 2](2-comparison.md) does not need $D$ as an input.

## 5. Worst-case accuracy and the physical question

Let $\mathcal E(\delta)$ be the infimum of the exact normalized reading plus $\delta\|\sigma\|_{\rm TV}$ over all the same admissible tests. This is a deterministic worst-case upper reading if each value of $F$ has an error at most $\delta F(a)$, relative to a fixed reference scale $F(a)$ taken as given. For every fixed $0<\eta<1$ and $0<\delta<1$,
$$
 \Phi(1/\delta)\le\mathcal E(\delta)
 \le\Phi(\delta^{-1+\eta})+\delta^\eta.
$$
Budgets above $1/\delta$ already cost more than one, and the other inequality follows by restricting the infimum. Thus (1) also holds with $\mathcal E(\delta)$ and $\log(1/\delta)$ replacing $\Phi(A)$ and $\log A$. For $D>0$, to push this optimized certificate to size $e^{-L}$ as $L\to\infty$, the leading cost in minus log absolute error is $\mathcal K(a/b)L^2/(4 b D)$ in these units. This describes a specific class of linear tests with bounded pointwise errors. It does not limit an exact identity or a bound proved directly on a composite observable.

There is a direct conditional application to YM-E5. If a construction in its actual physical phase shows that the limsup in (1) is at least some $\gamma>0$, the prior comparison gives
$$
                          m\ge \mathcal K(a/b)\gamma^2/(8b).
$$
No such lower bound on the exponent in the SU(2) phase has been deduced. Formula (1) also shows why one cannot manufacture the positive exponent solely by optimizing weights when the edge is zero.


## 6. Cross-check by positive-measure duality

There is a second interpretation of the error allowance. Set $f=F/F(a)$ and fix $\delta>0$. The quantity $\mathcal E(\delta)$ is the supremum of $p\ge0$ for which a positive sum of decaying exponentials **plus the constant $p$** approximates $f$ uniformly on $[a,b]$ within strict error $\delta$. This comparison allows general positive Laplace laws. It does not require the approximating laws to be stress correlators.

For any such approximation, integration against an admissible $\sigma$ gives $p\le\int f\,d\sigma+\delta\|\sigma\|_{\rm TV}$. Conversely let $p<\mathcal E(\delta)$. If the open ball of radius $\delta$ about $f-p$ in the real space $C[a,b]$ missed the convex cone generated by $e^{-sE}$, $E>0$, separation would give a nonzero real finite signed measure $\sigma$ nonnegative on the cone with
$$
 \int f\,d\sigma-p\int d\sigma+\delta\|\sigma\|_{\rm TV}\le0.
$$
The constant one and $f$ belong to the closure of the cone. For $f$ truncate at finite energy using the finite tilt at $a$, then approximate the bounded-range integral by finite sums. The strictly positive term $\delta\|\sigma\|_{\rm TV}$ then forces $\int d\sigma>0$, and normalizing the measure contradicts $p<\mathcal E(\delta)$. This proves equality. Because the error ball is open, the added constant can also be moved to an arbitrarily low positive energy without changing the supremum. The vacuum subtraction in the actual theory is unchanged. The result concerns the size of low weight that the specified tests cannot rule out at finite accuracy.
