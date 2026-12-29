# A full-band lower bound at small noise

## 1. Model and result

We use exactly the unfiltered channel of [#13428, equations (1)–(2)](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/proof.md), with $D,\gamma,P>0$ fixed. Thus on the real time axis, for $0\le z\le1$,
$$
 dU=-i(KU+\gamma |U|^2U)\,dz+\sqrt v\,k*d\mathcal W_z,\qquad
 K=-D\partial_t^2,\quad k(t)=\sin(\pi t)/(\pi t).
$$
The launch has Fourier support in $[-\pi,\pi]$. The driver before convolution is standard circular complex white noise in both variables. The receiver has only $\langle k(\cdot-j),U(1)\rangle+\sigma Z_j$, $0\le j<b$, with independent standard circular detector noises, independent of the optical noise. Each complex standard normal has mean squared modulus one. All generated frequencies propagate. All launch energy on the line counts against $bP$. We construct codes obeying the ceiling per word and with vanishing maximal error. Capacity here allows the mean ceiling and vanishing average error, with codes for every sufficiently large integer duration. Logs in rate statements are base two.

**Theorem 1.** There is an explicit $c=c(D,\gamma,P)>0$ independent of noise such that
$$
 \left[\log_2\frac{c}{v+\sigma^2}\right]_+
 \le C(P;v,\sigma^2)\le \log_2(1+(P+v)/\sigma^2),\qquad v,\sigma^2>0.
 \tag{1}
$$
Consequently at $v=\alpha\epsilon,\ \sigma^2=\beta\epsilon$ with fixed positive $\alpha,\beta$, the capacity is $\log_2(1/\epsilon)+O(1)$ as $\epsilon\downarrow0$. The same holds with $0<v\le A\epsilon$, $\sigma^2=\epsilon$. The duration limit is taken first, at each positive pair of variances. There is no change of the bandwidth, distance, dispersion or allowed power with noise.

The upper bound is [the previous energy converse, (U1)](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/converse.md), including the scaling in §1 of the previous capacity theorem. Our lower bound uses the full nonlinear noiseless field in the receiver's reference and a small **fixed** launch radius. It gives a bounded gap as both variances vanish proportionally. For the two finite operating points see [the separate certificate](finite.md).

## 2. A launch set with all dimensions and uniform peaks

Use an auxiliary circle of odd circumference $b$ with the $b$ complex in-band modes $|l|\le (b-1)/2$ and projector $\Pi$. Write $[q]=b^{-1}\int_0^b q$. Its distributed noise is $\sqrt v$ times independent standard circular Brownian motions in the orthonormal band modes. Define
$$
 h(\omega)=(1-|\omega|/\pi)_+,\qquad
 g(t)=\tfrac12 k(t/2)^2,\qquad
 g_b(t)=\sum_{q\in\mathbb Z}g(t+qb).
$$
These are a multiplier, its inverse transform and its periodization. The sums of all integer translates of $g$ are identically one by Fourier series. For complex $|a_j|\le R$, $0\le j<b$, launch
$$
 f=\sum_j a_j g(t-j),\qquad f_b=\sum_j a_j g_b(t-j)
$$
on the line and circle respectively. Both are bounded by $R$ and both have total squared norm at most $bR^2$ by the Fourier multiplier acting on orthonormal sinc translates. For the circle this follows also by a unitary discrete Fourier transform. Their derivatives of each fixed order are bounded uniformly by Bernstein's inequality. Equivalently reproduce them by a smooth compactly supported multiplier equal to one on the band.

Let $a$ be uniform on the product of disks. In orthonormal band coordinates the density of $f_b$ is bounded by
$$
 (\pi R^2)^{-b}\prod_l h(2\pi l/b)^{-2}
 =(\pi R^2)^{-b}\exp(2b+o(b)).
 \tag{2}
$$
Indeed the mean of $\log(1-2|l|/b)$ tends to $-1$ by Stirling applied to the product of the odd positive integers below $b$. The zero of $h$ at the band edge costs a finite rate per coordinate. No positive fraction of modes has been dropped.

## 3. An invertible estimate for the projected deterministic map

Put $d=D\pi^2$ and $S(z)=e^{-izK}$. We use
$$
 \|S(z)w\|_\infty\le H m\|w\|_\infty,\quad
 H=4\sqrt{1+4d^2},\quad 0\le z\le1
 \tag{3}
$$
for trigonometric polynomials of frequencies $|\omega|\le m\pi$, $m$ a positive integer. Expand $e^{-izdm^2 x^2}$ in the Fourier series on $[-1,1]$. The endpoint values agree. For its coefficients $c_j$, Parseval gives $\sum(1+j^2/m^4)|c_j|^2\le1+4d^2/\pi^2$. The reciprocal weights sum to at most $1+\pi m^2$. By Cauchy–Schwarz the sum of absolute coefficients is at most $Hm$. Each term implements a translation at $x=\omega/(m\pi)$, proving (3) even at the endpoints.

Take
$$
 R^2=\min(P,1/(100\gamma H^3)),\quad A=2HR,\quad
 Z=10dHR+\gamma A^3,\quad q=3\gamma A^2 e^{3\gamma A^2}<1 .
$$
The noiseless circle solution $X$ from $f_b$ satisfies $\|X\|_\infty\le A,\ \|X_z\|_\infty\le Z$ uniformly. To see this, expand the cubic Duhamel formula into terms of order $n$ in $\gamma$ (include the factor in the term). Term zero is $S(z)f_b$. At order $n\ge1$ sum over ordered triples of orders adding to $n-1$, conjugating the middle factor. Its bandwidth is at most $(2n+1)\pi$. Formula (3) and time integration give the majorant
$$
 HR\,T_n(3\gamma H^3 R^2 z)^n,\qquad
 T_0=1,\quad T_n=\sum_{r+s+t=n-1}T_r T_s T_t.
$$
Here $(2n+1)/n\le3$. The ternary tree numbers $T_n=\binom{3n}{n}/(2n+1)$ are at most $8^n$ (or encode an ordered tree by its preorder word with the final leaf removed). Thus the geometric ratio is at most $0.24$. The series converges with arbitrary fixed spatial derivatives by Bernstein. It satisfies the original integral equation by absolute convergence with the extra band factor. Since $\sum(2n+1)^2(0.24)^n<10$, the differential equation gives the bound for $X_z$.

Define $T(f_b)=\Pi X(1)$ in the same orthonormal coordinates. For any two launches in this convex set,
$$
 \|T(f_b)-T(f_b')-S(1)(f_b-f_b')\|_2\le q\|f_b-f_b'\|_2.
 \tag{4}
$$
Indeed the cubic is $3A^2$-Lipschitz on the disk. Duhamel and unitarity bound the solution difference by $e^{3\gamma A^2 z}$ times the input difference. Apply the integral equation once more and project. The unperturbed linear term lies entirely in the band. Hence the map is injective with inverse Lipschitz constant $(1-q)^{-1}$. The density bound (2) for the reference $T(f_b)$ is multiplied by at most $(1-q)^{-2b}$, by the real-dimensional change of variables (or the volume bound for a Lipschitz inverse). Also $\|T(f_b)\|_2^2\le bR^2$ by noiseless mass conservation.

## 4. An error of order the optical variance, uniform in duration

Set $W=U_b-X$, where $U_b$ is the noisy circle solution with the same initial field. Define $F(u)=|u|^2u$, $r=|W|$, and
$$
 B_X(W)=\tfrac12(|X+W|^4-|X|^4)-2\Re(\overline{F(X)}W)
       =|X|^2r^2+\tfrac12(|X+W|^2-|X|^2)^2 ,
\quad
 E=[r^2+D|W_t|^2+\gamma B_X(W)] .
$$
In particular $r^4\le4B_X(W)+8A^2r^2$. With $W$ held fixed the derivative of $B$ in $X$ pairs $2X_z$ with $F(U_b)-F(X)-DF(X)W$ in the real scalar product. This remainder has modulus at most $3A r^2+r^3$. In the part of $E$ following $[r^2]$, the other drift is zero since the $W$ gradient is $2(KW+\gamma(F(U_b)-F(X)))$ in the real pairing and the drift of $W$ is $-i/2$ times that gradient. The mass drift apart from noise is bounded by $2\gamma[A^2r^2+A r^3]$, expanding the cubic before taking the imaginary part. The total Itô correction is at most $v(1+d+2\gamma[|U_b|^2])$ by the band and the circular scalar Itô rule. Thus one may use
$$
 L=2\gamma(A^2+3AZ)+\gamma(A+Z)(1+8A^2)+4(A+Z),\qquad
 V=(1+d+2\gamma(R^2+2))e^L .
$$
Here $2r^3\le r^2+r^4$. For each fixed $0<v\le1$, uniformly over the launch set,
$$
 \Pr\{[|W(1)|^2]>V v+\eta\}\longrightarrow0\quad(\eta>0).          \tag{5}
$$

For details, stop at large fixed normalized mass and original Hamiltonian. The initial bounds are uniform by the band and $R$. The mass drift is $v$ and the Hamiltonian drift at most $v(d+2\gamma[|U_b|^2])$. Each stopped martingale tends uniformly to zero in probability. In fact Bessel bounds the bracket of a normalized linear pairing by a constant times $b^{-2}$ times its squared unnormalized norm, and $K$ can be transferred to the band noise. Up to stopping, $\sup |U_b|^3\le[|U_b|^3]+3\int |U_b|^2 |(U_b)_t|=O(b)$, hence $\int |U_b|^6=O(b^{5/3})$. This suffices for every cubic pairing. First the mass stays below $R^2+2$ with probability tending to one, then the Hamiltonian stays below a sufficiently large threshold by integration. With $E(0)=0$, Gronwall now proves (5). The regularity and the energy identities follow on each finite circle as in [the baseline line construction, §§2–4](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/line.md). No maximum bound on the noisy trajectory uniform in $b$ has been assumed.

## 5. Line receiver and decoding

Here and in the finite calculation we use the local approximation, sharp-slot and interior comparison results (L10)–(L13) of the [baseline line construction](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/line.md). We specify the changes for the present inputs.

* The deterministic bounds there for cutoffs and periodic data are uniform by §2, including the derivative tests of growing order by the band. On a fixed interior patch, $f_b-f$ and its first derivative tend to zero uniformly as the cell depth tends to infinity. The difference consists of the images with integer centers outside the block, whose individual contributions are $O(R/(1+|t-j|^2))$. Couple the band Brownian slots on the block as in (L13). The driver discrepancies on each fixed patch tend to zero in squared Hilbert–Schmidt norm into $H^1$. Comparing first in a fixed auxiliary volume and then letting that volume grow proves (L13) uniformly here. The scaling of the previous theorem covers all fixed positive $D,\gamma$.
* In either experiment apply a smooth contraction with frequency response supported inside the band and equal to one except in an edge set of relative length at most $\delta$. On the physical line apply the discrete convolution to the **received** slots extended by zero. Periodize that filter on the circle. Finally zero the two margins of $\lceil\sqrt b\rceil$ slots. Use common detector noises on the block. By §8 of the baseline line proof the two results differ by $o_{\Pr}(\sqrt b)$ in ordinary norm. Specifically the omitted raw slots have root second moment $O(1+\sqrt b)$ by (L12), absorbed by the rapidly decreasing filter tail. Fixed smooth continuous tests agree by (L13) and the uniform local second moments. Thus the comparison uses no extra observations.

Call the resulting linear operation on the periodic vector $J_b$. For either calculation let $T$ denote the noiseless reference vector before this operation. If the squared discrepancy per slot on the noisy circle is at most $d_*+o_{\Pr}(1)$, the processed line vector lies within distance $\sqrt{b(d_*+\eta)}$ of $J_b T$ with probability tending to one. For Theorem 1 take $d_*=Vv+\sigma^2$ by (5), contraction of $\Pi$ and the independent detector noise. Its cross term vanishes in probability by conditional variance.

For clarity, the volume estimate need not assume that the nonlinear reference avoids the band edges. There is a subspace of complex codimension $s\le\delta b+O(\sqrt b)$ on which the filter is the identity and the margin coordinates vanish. On this subspace $J_b^*$ is also the identity. Project a candidate test ball onto it. In the remaining $s$ dimensions bound the reference by its radius $\sqrt{bR^2}$. For a competing independent reference, (2) and (4) bound the probability by
$$
 \frac{e^{2b+o(b)}}{(\pi R^2)^b(1-q)^{2b}}
 \frac{(\pi b(d_*+\eta))^{b-s}}{(b-s)!}
 \frac{(\pi b R^2)^s}{s!}.
 \tag{6}
$$
At fixed noise take $\delta,\eta$ arbitrarily small, then choose the code for all sufficiently large $b$. By Stirling, the limiting upper exponent per slot as these slacks vanish is $\log(e^3 d_*/(R^2(1-q)^2))$ in natural units. Drawing independent candidates, requiring a unique match and using the union bound gives vanishing expected average error at every rate strictly below the negative exponent in bits. Fix a deterministic code and discard at most half its words to get maximal error tending to zero. Ignore one final slot for even duration. Taking
$$
 c=R^2(1-q)^2/(e^3 V)
$$
proves (1) since $V\ge1$ and the lower bound is trivial for $v>1$. There is no assertion about the limit along a fixed finite duration.

The same argument with reference density at most $(\pi p)^{-b}e^{-b(1-\eta/p)}(1+o(1))$ and reference radius $\sqrt{b(p+\eta)}$ yields all rates below $\log_2(p/d_*)$ as the shell width $\eta$ tends to zero. This is the version used in [the finite-power calculation](finite.md).
