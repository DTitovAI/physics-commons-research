# Uniform Gaussian stability for the active covariance correction

## 1. Statement and reduction

For the pure states and natural logarithms in [PC-91689](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91689), there is an absolute $C>0$ such that
$$
 h(X)+h(P)-\log(\pi e)-\log(\delta+1/(4\delta))
 \ \ge\ C\big(1-\sup_{g\in\mathcal G}|\langle\psi,g\rangle|^2\big)
 \qquad(0<\delta<1/2).
$$
The proof gives existence of a uniform constant, without a numerical value. The point requiring uniformity is that arbitrarily large oscillator energy is allowed even when the entropy deficit is small.

Displace to zero means, conjugate if needed to make the covariance nonnegative and dilate to equalize the two variances. These operations preserve the entropy sum, $\delta$ and Gaussian infidelity. Denote the resulting quadratures by $X_0,P_0$. Set $t=2\delta$ and pass to the canonical pair
$$
 X=\sqrt t X_0,\qquad P=(P_0-X_0)/\sqrt t.
$$
This is a dilation and a quadratic phase change, which map the pure Gaussian family onto itself. In the new position representation write the state as $f$, $P=-i\partial_x$. Then
$$
 K(f):=\|Pf\|_2^2=1,\qquad X+tP=\sqrt t P_0 .
$$
With $U_t=\exp(-itP^2/2)$, the position distribution of $U_t f$ is the law of $X+tP$. Write $H(f)=-\int |f|^2\log |f|^2$, with zero integrand at zero. The deficit becomes
$$
 H(f)+H(U_t f)-b_t,\qquad b_t=\log\big(\pi e(1+t^2)/2\big).
$$
Indeed the two entropy shifts add to $\log t$.

We will work on the entire unit sphere of $H^1(\mathbb R)$ in the sense $\|f\|_2=1$, including functions with infinite position variance. Put
$$
 \lambda_t=\frac{1-t^2}{1+t^2},\qquad
 J_t(f)=H(f)+H(U_t f)+\lambda_t K(f),\qquad 0\le t\le1.
$$
We prove that $J_t\ge b_t+\lambda_t$, and that, on $K=1$, even sequences with varying $t$ cannot approach the minimum with deficit of smaller order than the Gaussian infidelity. The endpoints serve as compactness tests.

## 2. Splitting and compactness

On bounded subsets of $H^1$, position densities are uniformly bounded, also after any $U_t$. In particular negative parts of the entropy integrands have bounded integrals. For a normalized function,
$\|f\|_\infty^2\le 2\|f'\|_2$, so $H(f)\ge-\log(2\sqrt{K(f)})$. Infinite entropy can only mean $+\infty$.

Here is the splitting fact used below. If $u_j$ are bounded in $H^1$, converge pointwise to $u\in H^1$ and have uniformly bounded entropies from above, then
$$
 H(u_j)=H(u)+H(u_j-u)+o(1).                                      \tag{1}
$$
We use unnormalized integrals. For $F(z)=-|z|^2\log |z|^2$, let $B(z)=|z|^2+|F(z)|$. Fatou gives $\int B(u)<\infty$. The inequality $B(v+w)\le C(B(v)+B(w))$ follows by comparison with the larger modulus, since $r^2(1+|\log r^2|)$ is increasing and doubling. Thus $\int B(u_j-u)$ is bounded. For any $\eta>0$,
$$
 |F(v+w)-F(v)|\le\eta B(v)+C_\eta B(w).
$$
For $|w|\le c|v|$, $c<1/2$, use the derivative bound $C|v|(1+|\log |v|^2|)$ on the segment and take $c$ small. Otherwise use doubling. Apply dominated convergence to the positive part of
$|F(u_j)-F(u_j-u)-F(u)|-\eta B(u_j-u)$, then let $\eta\downarrow0$. This proves (1).

For fixed $t<1$, let $B_t=\inf J_t$. It is finite and any minimizing sequence has bounded $K$ by $\lambda_t>0$ and the entropy lower bounds. Both entropies are then bounded above. The same compactness argument below works for $t_j\to t\in[0,1]$, when $K(f_j)$ is bounded, $B_{t_j}\to B_t$ and $J_{t_j}(f_j)-B_{t_j}\to0$.

For bounded $H^1$ data, free motion changes a finite entropy by at most $2K\,|\Delta t|$. Indeed use
$\rho=|U_s u|^2,\ j=\operatorname{Im}(\overline{U_s u}\,\partial_x U_s u)$, so $\partial_s\rho=-\partial_x j$. For the regularized integrand $-\rho\log(\rho+\varepsilon)$ the absolute time derivative of the integral is bounded by
$$
 2\int |\partial_x\rho|\,|j|/\rho\ \le\ 2\int |\partial_x U_s u|^2.
$$
This uses $2|\operatorname{Re}z\operatorname{Im}z|\le |z|^2$, with zero ratios defined as zero. First integrate for Schwartz data, then pass by $H^1$ approximation for fixed $\varepsilon$ (the integrand is Lipschitz in $\rho$ on bounded sets), and take $\varepsilon\downarrow0$ by monotone convergence after a constant multiple of $\rho$ is added.

Hence in the varying-parameter case, $J_t(f_j)-J_{t_j}(f_j)\to0$. We can work with the fixed limiting parameter.

Translate the functions so that $|f_j(0)|$ stays bounded below, possible by $H(f_j)\ge-\log\|f_j\|_\infty^2$. Pass to a weak $H^1$ limit $f\ne0$, locally uniform by one-dimensional compactness. Then $U_t f_j\rightharpoonup U_t f$ in $H^1$, also locally uniformly after extraction. Both limiting entropies are finite by Fatou. With $r_j=f_j-f$, equation (1) and weak convergence give
$$
 J_t(f_j)=J_t(f)+ H(r_j)+H(U_t r_j)+\lambda_t K(r_j)+o(1).
$$

If $a=\|f\|^2_2$, then $\|r_j\|_2^2\to1-a$. At mass $s>0$, the lower bound is $sB_t-2s\log s$ by rescaling. At $s=0$ use zero. Consequently
$$
 B_t\ge B_t-2a\log a-2(1-a)\log(1-a).
$$
This forces $a=1$. We obtain strong $L^2$ convergence and $f$ minimizes $J_t$. For fixed $t<1$ we also have strong $H^1$ convergence since each remainder entropy is bounded below by $-\|r_j\|^2\log M$ for a uniform density bound $M$, and $\lambda_t>0$. Thus a minimizer exists for fixed $t<1$, and among the minimizers a largest $K$ is attained.

## 3. A sharp auxiliary inequality, including equality

We give details to cover the weak limits of Section 2. They need not have finite oscillator energy.

### 3.1 Conditioning two copies

Take two normalized minimizing functions $f,g$ for $J_t$, where existence is initially being used only for $t<1$. Rotate their product by an arbitrary real orthogonal change of variables $(x,y)\mapsto(u,v)$, and call the resulting state $w$. Write $X_u,X_v$ for the positions and $Y_i=X_i+tP_i$. The sum of the two joint entropies in $X$ and in $Y$, plus $\lambda_t$ times the total kinetic energy, is $2B_t$. This follows by rotation invariance of the two-coordinate free propagator.

For fixed $X_v$, take the normalized slice of $w$ in the $u$ coordinate. For fixed $Y_u$, take the normalized slice of $U_t^{(u)}w$ in the $v$ coordinate. Condition only at positive marginal density and weight each slice by that density. The sum of their two mean $J_t$'s equals
$$
 2B_t-2 I(X_v;Y_u).                                               \tag{2}
$$
Indeed the four conditional entropies are
$h(X_u|X_v), h(Y_u|X_v), h(X_v|Y_u), h(Y_v|Y_u)$.
The mixed pair has density $|U_t^{(u)}w|^2$. The two mean kinetic terms add to the total by unitarity in the other coordinate. This proves (2) by the chain rule.

For clarity, all these entropy identities are finite. Each position marginal in these representations is bounded by the one-dimensional Sobolev estimate applied to a Hilbert-space-valued function. In each slicing direction the mean conditional kinetic energy is finite. Hence the mean negative part of a conditional entropy integrand is finite by the bound $\log^+(2\sqrt{K_{\rm slice}})$ on its negative contribution. For the two unmixed joint densities, finiteness of the joint entropy now implies finiteness of the marginal and conditional entropies by factoring the densities. For the mixed density both marginals have just been treated. Its negative entropy part is integrable by the same slicing bound and its entropy is at most the sum of the marginal entropies by relative entropy against their product. These arguments apply to arbitrary $H^1$ minimizing inputs.

Every normalized slice has $J_t\ge B_t$, so $X_v,Y_u$ are independent and almost every slice of each kind is itself a minimizer.

### 3.2 Existence of a Gaussian minimizer for $t<1$

Every minimizer has zero mean momentum, since modulation preserves both entropies and a nonzero mean would allow strict reduction of $K$. Take $g=f$ maximizing $K$ among minimizers. For any rotation, the mean kinetic energy of the first family of slices is exactly $K=K(f)$, since the two initial means of momentum are zero. It follows from maximality that almost every such slice has kinetic energy $K$, and each has mean momentum zero.

Put $\rho=|f|^2,\ j=\operatorname{Im}(\bar f f'),\ d=|f'|^2$, and denote their transforms with kernel $e^{iax}$ by $R,J,D$. These functions are continuous, $R(0)=1$. Choose $v$ in the direction $(a,b)$ and $u$ in the perpendicular direction $(b,-a)$. Multiply the two conditional identities by the marginal density and Fourier transform in $v$ at frequency $\sqrt{a^2+b^2}$. After clearing normalization this gives
$$
 bJ(a)R(b)-aR(a)J(b)=0,
$$
$$
 b^2[D(a)-KR(a)]R(b)+a^2R(a)[D(b)-KR(b)]
 -2ab[-abR(a)R(b)/4+J(a)J(b)]=0.                                \tag{3}
$$
For the cross term use $\bar f f'=\rho'/2+ij$. Fixing one small nonzero $b$ gives $J(a)=i\ell aR(a)$ for every $a$, with $\ell$ real by reality of $j$. Putting $a=b$ in the second equation first at small nonzero frequencies and then fixing such a $b$ in (3) yields, including at zeros of $R$,
$$
 D(a)=(K-ca^2)R(a),\qquad c=1/4+\ell^2.
$$
Thus $j=-\ell\rho'$ and $d=K\rho+c\rho''$ distributionally. In particular $\rho\in W^{2,1}_{\rm loc}$. Wherever $\rho>0$, $d=((\rho')^2/4+j^2)/\rho$, and so $(\log\rho)''=-K/c$. On each positivity interval $\rho$ is an exponential of a quadratic and cannot approach zero at a finite endpoint. Hence it is positive on the whole line. The phase derivative $j/\rho$ is affine. This proves Gaussianity.

### 3.3 Sharp value

For a pure Gaussian with momentum variance $k>0$, write $s=\operatorname{Cov}(X+tP/2,P)$ with symmetrized covariance. The two variances are
$$
 V_\pm=\frac{1/4+(s\pm tk/2)^2}{k},\qquad
 V_+V_-=\frac{(1/4+s^2-t^2k^2/4)^2}{k^2}+t^2/4 .
$$
Minimizing the entropy sum at fixed $k$ gives $\log[(\pi e/2)(k^{-1}+t^2k)]$ for $tk\le1$, and $\log(\pi e t)$ for $tk\ge1$. In the first range the derivative is $-(1-t^2k^2)/(k(1+t^2k^2))$, strictly increasing up to the junction. After adding $\lambda_t k$, the unique minimizing $k$ for $t<1$ is 1, with $s=0$. Therefore
$$
 B_t=b_t+\lambda_t,\qquad
 V_t=(1+t^2)/4,\quad K=1,\quad \operatorname{Cov}(X,P)=-t/2.       \tag{4}
$$
Here $V_t$ is the common position variance before and after propagation for a minimizing Gaussian. By the continuity estimate of Section 2, the lower bound extends to $t=1$ on $H^1$, and the same Gaussian parameters give equality. This proves continuity of $B_t$ on the closed interval.

### 3.4 Rigidity of the limits

At $t=0$ every minimizer has $K=1$, by dilating $f(x)\mapsto r^{1/2}f(rx)$, which changes the objective by $-2\log r+(r^2-1)K$. Thus Section 3.2 applies to every minimizer there.

For $0<t\le1$, mix any minimizer $f$ with a Gaussian minimizer $g(x)=C\exp(-A x^2/2)$, $\operatorname{Re} A>0$, at $u=(x+y)/\sqrt2,\ v=(x-y)/\sqrt2$. By (2) the joint density of $v,Y_u$ factors. Both marginals are convolutions with positive Gaussians after scaling, hence continuous and everywhere positive. The free kernel in $u$ gives, at $Y_u=q$, up to a continuous nonvanishing factor, the amplitude
$$
 F\big(\sqrt2(A-i/t)v-i\sqrt2 q/t\big),\qquad
 F(z)=\int f(x)e^{-Ax^2/2+ix^2/t+zx}\,dx .
$$
Indeed $y=x-\sqrt2v,\ u=\sqrt2x-v$. The representative is continuous by Gaussian damping. Thus the factorization holds everywhere, and the real linear argument ranges over $\mathbb C$. The entire function $F$ has no zeros and $|F(z)|\le C_1\exp(C_2|z|^2)$ by Cauchy–Schwarz. An entire logarithm has real part bounded above on a radius $R$ disk by $O(1+R^2)$, hence is quadratic or lower by Borel–Carathéodory on the half disk and Cauchy's estimates. On the imaginary axis $F$ is a Fourier transform of an integrable function and tends to zero at both ends. It is therefore a decaying complex Gaussian there. Fourier inversion and cancellation of the fixed Gaussian factor, using $f\in L^2$, show that $f$ itself is Gaussian.

For a minimizing limit with $K\le1$ at $t=1$, Section 3.3 requires $k\ge1$, hence $k=K=1$, zero mean momentum and $s=0$. For every limiting parameter, after translation and phase the weak limit is consequently the centered Gaussian of (4).

## 4. Uniform stability

Suppose the conclusion fails. By the reduction and (4) we may take normalized $f_j$ with $K(f_j)=1,\ t_j\to t\in[0,1]$, positive infidelities $D_j$ and
$$
 0\le J_{t_j}(f_j)-B_{t_j}=o(D_j).
$$
After translations and phases, Sections 2 and 3 give $f_j\to g_t$ in $L^2$, with $g_t$ the centered Gaussian in (4). In particular $D_j\to0$.

### 4.1 Removing all Gaussian directions

For large $j$ choose a maximizing Gaussian $g_j$ with positive real overlap. This can be done in a compact parameter neighborhood of $g_t$. Indeed two normalized Gaussians of real widths $a,b>0$, centers $u,v$, have overlap modulus at most
$$
 \left(\frac{2\sqrt{ab}}{a+b}\right)^{1/2}
 e^{-ab(u-v)^2/(2(a+b))}
$$
by taking absolute values. Approaching 1 against $g_t$ thus forces width and center convergence. Integrating the phase against the product of the amplitudes, which normalizes to a real Gaussian of variance $s^2=1/(a+b)$, gives an additional modulus
$(1+d^2s^4)^{-1/4}\exp[-s^2 l^2/(2(1+d^2s^4))]$
for phase difference $d z^2/2+l z+\text{constant}$ in the centered variable. This forces chirp and modulation convergence too. Compactness for sufficiently high overlaps and the triangle inequality yield the assertion. Choose phases so that $g_j\to g_t$.

Let $\epsilon_j=\sqrt{D_j}$, $a_j=\sqrt{1-\epsilon_j^2}$ and write $f_j=a_jg_j+r_j$. Differentiating the overlap at a maximum gives
$$
 \|r_j\|_2=\epsilon_j,\qquad r_j\perp
 \operatorname{span}_{\mathbb C}\{g_j,xg_j,x^2g_j\}.              \tag{5}
$$
In fact modulation and quadratic phase give imaginary variations, and translation and real width supply the real ones, up to the lower degrees. This orthogonality also holds for the propagated pair, since $U_s^*XU_s=X+sP$ and $P$ acts on Gaussians by an affine multiplier. Moreover $\langle P g_j,P r_j\rangle=0$. Both $r_j$ and $U_{t_j}r_j$ have bounded $H^1$ norms and hence uniform norms $O(\sqrt{\epsilon_j})$.

### 4.2 A tail estimate that does not require a weighted perturbation norm

For complex $z\ne0,w$ the real Hessian of $F(z)=-|z|^2\log |z|^2$ has smaller eigenvalue $-2\log|z|^2-6$. Integration on the line segment gives
$$
 F(z+w)\ \ge\ F(z)+dF(z)[w]+
           [-\log (|z|+|w|)^2-3]|w|^2.                          \tag{6}
$$
The logarithmic singularity on a segment through zero is integrable, and the first derivative is continuous at zero. Use this at both times $s=0,t_j$ (counted twice if equal) with $z=a_j U_sg_j,\ w=U_s r_j$. The integrated linear term vanishes by (5) as $\log |U_sg_j|^2$ is quadratic. The bracket, denoted $W_{j,s}$, is bounded below by
$$
 \min(c_0 x^2,\log(1/\epsilon_j))-C_0
$$
with fixed $c_0>0,C_0<\infty$, by the Gaussian bound and the uniform norms just obtained. On compact sets these brackets converge uniformly to $-\log|U_{s_*}g_t|^2-3$ for $s_*=0,t$.

Set $v_j=r_j/\epsilon_j$, $\|v_j\|_2=1$. Homogeneity gives
$J_{t_j}(a_jg_j)=a_j^2J_{t_j}(g_j)-2a_j^2\log a_j^2$.
Using $J_{t_j}(g_j)\ge B_{t_j}$, we conclude
$$
 o(1)\ \ge\ 2-B_{t_j}+o(1)
   +\lambda_{t_j} K(v_j)+
     \sum_{s=0,t_j}\int W_{j,s}|U_s v_j|^2.                       \tag{7}
$$
Thus $v_j$ and $U_{t_j}v_j$ are tight in position in squared norm. Explicitly, for each large $R$ the limsup of either squared tail is at most a fixed constant divided by $R^2$.

The normalized remainders are precompact in $L^2$. For $t<1$ this follows from (7), local compactness and tightness. For $t=1$ use the free kernel
$$
 |U_{t_j}v_j(x)|=t_j^{-1/2}
 |\mathcal F(e^{iy^2/(2t_j)}v_j(y))(x/t_j)|.
$$
The chirped functions and their Fourier transforms are both tight since $t_j$ stays away from zero. Simultaneous tightness implies precompactness by cutting off in both variables (the composed truncations are Hilbert–Schmidt). Removing the converging chirps preserves it.

### 4.3 The spectral gap

Pass to $v_j\to v$ strongly, so $\|v\|_2=1$, $U_{t_j}v_j\to U_t v$, and (5) holds for $v,g_t$. Use local convergence and the lower bound in (6), adding a constant before Fatou. Use lower semicontinuity of the kinetic term for $t<1$ and discard it for $t=1$. Formula (4) makes (7) imply
$$
 0\ \ge\
 \frac{\|Xv\|^2+\|X U_t v\|^2}{2V_t}
      +\lambda_t K(v)-(1+\lambda_t)-4 .                          \tag{8}
$$
Indeed each limiting bracket is $x^2/(2V_t)+\frac12\log(2\pi V_t)-3$, and $b_t=\log(2\pi V_t)+1$. At $t=1$, finiteness of both position terms implies $Pv\in L^2$ by $U_t^*XU_t=X+tP$ distributionally. Thus all the following identities are quadratic form identities on their natural domains.

The positive form in (8) is that of
$$
 \frac{4(X+tP/2)^2+P^2}{1+t^2}.
$$
It is a free conjugate of the oscillator $(4X^2+P^2)/(1+t^2)$, with eigenvalues $(2m+1)2/(1+t^2)$, $m=0,1,\ldots$. Its ground state is $g_t$, and the span of its first three eigenfunctions is exactly the polynomial span in (5), by conjugating the first three Hermite functions. The form is therefore at least $7(1+\lambda_t)$. The right side of (8) is at least $6(1+\lambda_t)-4\ge2$, a contradiction.

This excludes a vanishing ratio and proves the claimed uniform inequality. The number 2 in the contradiction is a local lower estimate in a limiting argument. It is not asserted to be a global constant.

## 5. Scope and comparison

The question on [the card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91689) concerns infidelity to the **whole** pure Gaussian family. The proof needs neither a uniform second moment nor finite-dimensional approximation. The conditional argument applies on the larger $H^1$ domain after the change of variables. The conclusion for the card uses its pure-state and moment assumptions.

[Walborn and Cerf](https://arxiv.org/abs/2612.43831), equation (29) and Appendix B, concern the entropy bound and numerical variation through finitely many oscillator levels. The card also credits a subsequent Gaussian-kernel proof of nonnegativity. [Lian](https://hexagonmath.org/pdf/2612.01035v1), Theorem 1.1, gives a related exact minimum for a positive weighted set of quadratures. On finite-energy inputs one can see the connection by adding momentum entropy with weight $2\lambda_t$ to the two position entropies for $0<t<1$. Its Gaussian upper bound gives $2\lambda_t h(P)\le\lambda_t\log(2\pi e)+\lambda_t(K-1)$. We use a direct proof for the energy penalty so the limiting states do not need a finite position moment. The quantitative step is the two-time truncation and the gap after (5). No priority for the underlying nonnegativity inequality is claimed.

### Supplementary check

The numerical test concerns $J_t$ on perturbations in one Hermite mode $m\ge3$ at a time. Before and after the free propagation the scaled Hermite polynomial acquires relative phases $\theta\pm m\arctan t$, from propagation over the two half times from the waist of the Gaussian. The normalized perturbation coefficients are $\sqrt{1-\epsilon^2}$ and $\epsilon e^{i\theta}$. The quadratic coefficient of $J_t-B_t$ is
$$
 2m(1+\lambda_t)-2\sum_{\pm}\cos^2(\theta\pm m\arctan t).
$$
Indeed the quadratic form in (8) above its ground value gives the first term. For the exact Hessian in each entropy the radial second derivative contributes $-2\cos^2$ beyond the tangential term, in place of the common lower estimate $-2$ used in (6). These smooth variations can be differentiated by first restricting the scaled coordinate to $|y|\le\epsilon^{-1/(2m)}$, where the relative polynomial perturbation tends to zero uniformly. Outside, Gaussian decay bounds the entropy and Taylor terms by $o(\epsilon^2)$. The [program](check.py) compares this coefficient with finite perturbations, including both endpoint parameters. No numerical estimate enters the proof.
