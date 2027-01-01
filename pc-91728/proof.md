# An all-strength many-mode theorem and a parity law for GUE crosstalk

Denis Titov · PC-91728 · Partial result

## 1. Statement

Use the variance convention in [the question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91728). Write $U=e^{i\sigma H}$, let $h_r$ be the complete homogeneous symmetric polynomial on its eigenvalues, and put
$$
 q_r=\mathbb E|h_r|^2,\qquad q_0=1,\qquad
 D_k(M)=\inf_{\sigma\in\mathbb R}\frac{q_k}{q_{k-1}} .
$$
The denominator is strictly positive by continuity near $H=0$. Write $j_*$ for the first positive zero of $J_1$.

**Theorem.** For every fixed positive integer $k$,
$$
 \lim_{M\to\infty}D_k(M)=
 \begin{cases}
 +\infty & k\text{ even},\\
 C_*=\tfrac12 j_*^2 J_0(j_*)^2>1 & k\text{ odd}.
 \end{cases}                                                     \tag{1}
$$
In particular for each $k$ there is an $M_0(k)$ such that **every** $M\ge M_0(k)$ and **every** real noise strength have $\varepsilon_k(M;\sigma)>0$. The infimum is taken *before* the limit. For odd $k$, any sequence realizing the limiting ratio must have $2\sqrt M|\sigma|\to j_*$. The ratio in (1) is a sign test, not the attenuation itself.

Indeed
$$
 d_k(M)\,\varepsilon_k=q_k-q_{k-1},\qquad
 d_k(M)=\binom{M+k-1}{k}^2-\binom{M+k-2}{k-1}^2>0.            \tag{2}
$$
This is the standard character reduction. The endomorphisms of the $r$th symmetric power are the multiplicity-one sum of the sectors $(l,0,\ldots,0,-l)$ for $0\le l\le r$. Subtract characters at $r=k$ and $r=k-1$. The averaged conjugation acts by a scalar on the last sector, whose extreme weight vector is $|1^k\rangle\langle M^k|$. Its diagonal matrix element gives exactly the expectation in the question. See [Baumann, Kis, Koltai and Vattay](https://arxiv.org/abs/2612.03989), (6), Theorem 2 and Proposition 6.

For context the [trureturing chapter](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/baumannkiskoltaivattay2026guecrosstalk.html) includes all-strength results for $k=1,2$, three modes, and sufficiently high rank at fixed mode count. See also its [four-mode companion](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html). Here we let the mode count grow, at each arbitrary fixed rank, and optimize the adjacent-character ratio over noise. The proof gives no effective general cutoff or control when $k,M$ grow together.

## 2. Trace variables

By symmetry set $v=\sqrt M|\sigma|$, $X=H/\sqrt M$, $p_a=\mathrm{Tr}\,e^{iavX}$ for $1\le a\le k$. We use the formal polynomial identities
$$
 h_r=[z^r]\exp\left(\sum_{a=1}^k p_a z^a/a\right),\qquad
 \partial_{p_1} h_k=h_{k-1}\quad (r\le k).                   \tag{3}
$$
Consider any sequence $M\to\infty$. Pass to subsequences with $v\to v_0<\infty$ or $v\to\infty$.

Here are the normalizations used throughout. By the Hermitian eigenvalue change of variables the eigenvalues have density proportional to the squared Vandermonde times $\prod e^{-M x_i^2/2}$. With $\psi_n$ the normalized real Hermite functions for this weight (orthonormal polynomials with positive leading coefficients times the square root of the weight), this is the square of the Slater determinant divided by $M!$. Put $P=P_M$ for the projection onto indices $0,\ldots,M-1$, $K_M$ its kernel. Integrating the determinant by expansion gives
$$
 \mathbb E\exp(z\mathrm{Tr} f(X))=\det(Pe^{zf}P|_{\mathrm{ran}P}),\qquad
 \operatorname{Var}(\mathrm{Tr} f(X))=
 \|(1-P)fP\|_{\rm HS}^2=
 \frac12\iint|f(x)-f(y)|^2 K_M(x,y)^2\,dx\,dy,                 \tag{4}
$$
for bounded real $f$. Polarization gives the variance with modulus for complex $f$ (the kernel is real). Here $f$ on the right acts by multiplication. The recurrence is
$$
 x\psi_n=\sqrt{(n+1)/M}\,\psi_{n+1}+\sqrt{n/M}\,\psi_{n-1}.
$$

## 3. Escaping frequencies

Suppose $v\to\infty$ with **no** comparison assumed between $M$ and $v$. Let $Y$ be the real vector of real and imaginary parts of $p_1,\ldots,p_k$, and $S$ its covariance. We prove
$$
 \lambda_{\min}(S)\longrightarrow\infty.                    \tag{5}
$$

Use the fixed interval $I=[1/2,1]$. On $I$ the three measures with densities $\psi_M^2,\psi_{M-1}^2,\psi_M\psi_{M-1}$ converge weakly to
$$
 d\rho,\ d\rho,\ (x/2)d\rho,\qquad
 d\rho=\frac{dx}{\pi\sqrt{4-x^2}}.
$$
Indeed on the whole line fixed moments follow by the recurrence. Each path of fixed length near index $M$ has limiting step weights 1, so the diagonal and adjacent moments are the zeroth and first Fourier coefficients of $(2\cos\theta)^n$. Tightness and convergence follow from the higher even moments and compact support of the limit, using polarization for the cross term. The endpoints have no atoms.

Furthermore, against any fixed continuous test function on $I$, all three measures multiplied by $e^{i l v x}$ converge to zero for each fixed nonzero integer $l$. To see the required uniformity, each of the functions $w=\psi_n$ for $n=M,M-1$ solves
$$
 w''+M^2 Q_n(x)w=0,\qquad Q_n=(n+1/2)/M-x^2/4.
$$
On $[0,1]$, $Q_n$ stays uniformly positive for large $M$. With $s=\int_0^x\sqrt{Q_n}$ and $W=Q_n^{1/4}w$, substitution gives $W_{ss}+M^2W=B_n W$ with $B_n$ uniformly bounded by the bounds for $Q_n,Q_n',Q_n''$ and $1/Q_n$. Initial values $W(0),W_s(0)/M$ are bounded. In fact
$$
 |\psi_{2r}(0)|=(M/(2\pi))^{1/4}\frac{\sqrt{(2r)!}}{2^r r!},
 \qquad \psi'_{2r+1}(0)=\sqrt{M(2r+1)}\,\psi_{2r}(0),
$$
and the other initial data vanish by parity. Stirling's formula suffices. Variation of constants gives a sine-cosine combination with bounded coefficients plus uniform $O(1/M)$ error, since the integral term is bounded by $C\sup|W|/M$. In the products, difference phases $M(s_n-s_m)$ have bounded first derivative and yield vanishing integrals by integration by parts against $e^{ilvx}$. For sum phases $\pm M(s_n+s_m)+lvx$ the second derivative has constant sign and magnitude at least $c M$ on $I$. The oscillatory integral is $O(M^{-1/2})$ for smooth amplitudes: cut out where the first derivative has modulus below $\sqrt M$ and integrate by parts on the rest. Smooth approximation covers continuous tests. This proves the assertion also at frequencies comparable to the matrix dimension.

Take any unit vector of real coefficients, possibly varying with $M$, and set $f(x)=\sum_{a=1}^k(c_a\cos(avx)+s_a\sin(avx))$ for it. Restrict (4) to $I^2$ with a continuous cutoff $0\le\chi\le1$ vanishing near $x=y$. By the recurrence,
$$
 (x-y)K_M(x,y)=\psi_M(x)\psi_{M-1}(y)-\psi_{M-1}(x)\psi_M(y).
$$
After squaring, only the constant Fourier coefficient of $(f(x)-f(y))^2$ in the two phase variables survives, and it equals 1. This follows from the preceding weak limits by product approximation with total variations bounded, uniformly over the finitely many coefficients. The truncated variance therefore tends to
$$
 \iint_{I^2}\chi(x,y)\frac{1-xy/4}{(x-y)^2}\,d\rho(x)d\rho(y).
$$
This can be made arbitrarily large by first fixing successively narrower diagonal exclusions. The uncut integrand in (4) is nonnegative. This proves (5).

**Polynomial comparison.** The whitened vector $Z=S^{-1/2}(Y-\mathbb E Y)$ has moments of every fixed order converging to standard real Gaussian moments. Here is a proof to avoid assumptions on the speed in (5). Each fixed real linear combination is a centered statistic of a real function $g$ with $\|g\|_\infty=o(1)$ and bounded variance. Expanding the log determinant in (4), its cumulant of order $r\ge3$ is bounded by
$$
 C_r\|g\|_\infty^{r-2}\|(1-P)gP\|_{\rm HS}^2.
$$
Indeed expand each trace of products of $Pg^aP$ by inserting $P+(1-P)$ between successive multiplications. Terms using only $P$ cancel by the scalar identity $\log(e^z)=z$. All other closed paths contain a crossing in both directions. Bound those two factors in Hilbert-Schmidt norm and the others in operator norm. This proves moment convergence by the moment-cumulant identities and polarization.

On the finite-dimensional space of complex polynomials of degree at most $k$ in $2k$ real variables, the $L^2$ Gram matrix under $Z$ thus converges to a positive definite matrix. Consequently the $L^2$ norm of any directional derivative is bounded by a constant depending only on $k$ times the direction length and the polynomial norm, **including for varying coefficients**. Write $h_k$ in the coordinates $Y=\mathbb EY+S^{1/2}Z$. Differentiation of $h_k$ in the first real coordinate of $Y$ is $h_{k-1}$ by (3), corresponding to direction $S^{-1/2}e_1$ in $Z$. Hence
$$
 q_{k-1}\le C_k\lambda_{\min}(S)^{-1}q_k.
$$
Thus an escaping frequency always gives a divergent ratio.
## 4. Bounded frequencies

If $v\to v_0<\infty$, put $m(w)=J_1(2w)/w$ with $m(0)=1$. Then
$$
 \mathbb E p_a/M\to m(av_0),\qquad
 \mathbb E|p_1-\mathbb Ep_1|^2\to V(2v_0),\qquad
 V(t)=\sum_{l=1}^\infty l J_l(t)^2.                           \tag{6}
$$
All means are real. All centered $p_a$ are bounded in every fixed $L^r$, by Gaussian concentration for Lipschitz functions: the real and imaginary trace functions are $av$-Lipschitz in the independent standard Gaussian coordinates by the trace differential, the Hilbert-Schmidt bound and the $1/\sqrt M$ scaling. The embedding of those coordinates into $H$ is an isometry for the Frobenius norm.

For the mean, the recurrence averaged over the first $M$ diagonal indices gives limiting moments 0 for odd orders and $\binom{2n}{n}\int_0^1 u^n\,du$ for order $2n$, by the same fixed-path argument with step weight $\sqrt{u}$ at index fraction $u$. For the variance, first take a polynomial in (4). Only finitely many paths cross the index cut. In the limit a displacement $l>0$ across the cut has $l$ possible starting indices, and its matrix element is the $l$th Fourier coefficient of the polynomial evaluated at $2\cos\theta$. Both passages extend to exponentials at bounded frequencies by Taylor expansion: a path of length $n$ starting below $M$ has weight at most $\sqrt{(n+1)!}$, there are at most $2^n$ paths per start, and at most $n$ possible starting indices for the crossing block. Hence the Taylor series converges uniformly in the crossing Hilbert-Schmidt norm and in normalized trace. This gives (6) by the Bessel power series and the Fourier coefficients $i^lJ_l(2v_0)$.

### A strict Bessel gap

For every positive zero $j$ of $J_1$,
$$
 J_1(2j)>0,\qquad
 V(j)=j^2 J_0(j)^2/2\ge C_*>1,                               \tag{7}
$$
with equality in the weak inequality only at the first zero. In fact
$V(t)=t^2(J_0^2+J_1^2)/2-tJ_0J_1/2$:
differentiate the series using $2J'_l=J_{l-1}-J_{l+1}$ to obtain $V'=\sum_{l\ge0}J_lJ_{l+1}$. The derivative of the latter telescopes to $(J_0^2-J_1^2)/2$, as does that of $t(J_0^2+J_1^2)/2$. The values at zero give the formula.

For clarity, let $u=\sqrt{t}J_1(t)$, $q=1-3/(4t^2)$. Then $u''+qu=0$. On $t\ge\pi$ write $(u,u')=R(\sin\theta,\cos\theta)$ with the phase chosen by the standard [large-argument Bessel asymptotic](https://dlmf.nist.gov/10.17). We get
$$
 \theta'=1-\frac{3}{4t^2}\sin^2\theta,\qquad
 \theta=t-\pi/4+\delta(t),\qquad 0\le\delta(t)\le 3/(4t).
$$
There is no positive zero up to $\pi$, since $J_1(t)=(2/\pi)\int_0^1 x\sin(tx)/\sqrt{1-x^2}\,dx$. Thus $j\ge5\pi/4-3/(4\pi)>3.68$ and, modulo $2\pi$, the phase at $2j$ is $\pi/4-2\delta(j)+\delta(2j)\in(0,\pi)$. This proves the sign. The energy $E=u'^2+qu^2$ increases, while $E/q$ decreases, by differentiation. Both tend to $2/\pi$. At a zero, $V(j)=jE(j)/2$ by $J'_1(j)=J_0(j)$. This increases strictly along the zeros and is bounded below by $j(1-3/(4j^2))/\pi>1$.

## 5. The competing partitions and the optimum

Write $\mu=\mathbb E p_1$. When $|\mu|/\sqrt M\to\infty$, the term $\mu^r/r!$ dominates $h_r$ in the sense of relative $L^2$ error $o(1)$: $|p_a|\le M$ and every part $a\ge2$ costs a factor at most $M/|\mu|^a$. The ratio diverges. Otherwise pass to a subsequence with $\mu/\sqrt M\to b\in\mathbb R$. Necessarily $2v_0=j$ is a positive zero of $J_1$. Set $A=m(2v_0)$ and $B=m(3v_0)$. By (7), $A>0$. Then
$$
 M^{-r/2}h_r\ \longrightarrow\ [z^r]\exp(bz+Az^2/2)
 \quad\text{in }L^2
$$
by (3) and the centered moment bounds. The coefficient is strictly positive for even $r$ and has the sign of $b$ for odd $r$ if $b\ne0$. Thus for even $k$, or for $b\ne0$, the ratio diverges (the denominator is $O(M^{k-1})$).

Let $k=2l+1$ and $b=0$. Set $a_l=(A/2)^l/l!$. We have $M^{-l}h_{2l}\to a_l$. If $\mu$ stays bounded then
$$
 M^{-l}h_{2l+1}=a_l\left(p_1+\frac{2lB}{3A}\right)+o_{L^2}(1).
                                                                    \tag{8}
$$
The only order-$M^l$ terms use either one singleton and $l$ pairs, or one triple and $l-1$ pairs (absent for $l=0$). If instead $|\mu|\to\infty$ but $|\mu|=o(\sqrt M)$, then $M^{-l}h_{2l+1}/\mu\to a_l$ in $L^2$. Indeed with $s\ge1$ singletons the relative factor is bounded by a constant times $(|\mu|/\sqrt M)^{s-1}$, with an extra $M^{-1/2}$ for any part of size at least three. With no singleton there are at most $l$ parts and division by $\mu$ suffices. This case again gives divergence. In the bounded case (8) gives
$$
 q_k/q_{k-1}=V(j)+\left(\mu+\frac{2lB}{3A}\right)^2+o(1).       \tag{9}
$$
These subsequence alternatives prove the lower bounds in (1), by taking approximate minimizers. They also force the first zero for any sequence attaining $C_*$.

Finally fix $j=j_*$ and choose $v=v_M\to j_*/2$ so that $\mu=-2lB/(3A)$ exactly. This is possible by continuity: on either side of the simple zero the normalized mean tends to strictly opposite signs. Choose the closest such root in a fixed small closed interval, using arbitrarily small brackets to see convergence. Equation (9) proves sharpness. This completes the proof.

**Check.** The [short program](check.py) brackets $j_*$ by rational Bessel series (the phase estimate in §4 identifies the first root) and gives $1.1908188942<C_*<1.1908188943$. It also computes some finite-$M$ ratios directly from (4). These numerical examples illustrate the scaling and are not used in the proof.

**Remaining question.** The conclusion for any fixed finite collection of sectors holds simultaneously once $M$ is large enough. A sequence of failures with unbounded mode count would have to leave every bounded range of ranks. This does not exclude individual finite cases or joint growth of the two parameters.
