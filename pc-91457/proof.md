# A variable passive point trap beats every fixed first-order gain

## 1. Statement

For [PC-91457](https://github.com/OpenRSI-Foundation/physics-commons/issues/14253) the answer is **no**. In the infinite unit-hopping chain of the question, started at $\delta_d$ and with potential $-i\gamma(t)$ at zero, we obtain
$$
 \boxed{\displaystyle\lim_{d\to\infty}d(P_d^*-1/4)=+\infty .}
$$
Here $P_d^*$ is the supremum of the fraction of squared norm absorbed over deterministic nonnegative locally integrable rates. In fact, for any fixed requested gain the rates used below are bounded for each $d$. There is no common bandwidth constraint. No claim is made about the sharp divergence rate.

X. Zhang and Z. Cui's [pinned proposal note](https://github.com/DelicateNorman/tunable-point-trap/blob/7bde517ee1bb019d93c04a6cb9f536e8f52644ee/proof.pdf) proves an upper bound $1/4+O(\log d/d)$ and constructs a positive gain above $1/4$ of order $1/d$ with coefficient greater than $0.02257$. We use their matched trajectory and reciprocal-time scaling (§§1–5), with details below. The upper bound is consistent with our conclusion and is not needed to prove it. For the fixed-rate setting see [Krapivsky, Luck and Mallick, §3](https://arxiv.org/abs/1311.6298).

The proof has three steps. On a finite reciprocal-time interval, a fast phase modulation gives access to complex envelope sources with positive instantaneous work. Dropping this sign temporarily, a one-sided Fourier argument gives arbitrarily large integrated gain. We then restore the sign by storing and returning part of the incident wave in a much faster oscillation of the envelope. This last step includes the cost of starting with the prescribed state. For each target, we fix the free perturbation and the slow interval, then choose the seed amplitude, then the envelope oscillation scale and finally a threshold for $d$.

## 2. Normalization and the matched trajectory

Write $\psi_0=(-i)^d y$ and $f=\gamma y$. We also use auxiliary evolutions with a prescribed real source $-(-i)^d f(t)\delta_0$ in $\dot\psi$. Fourier transformation of free hopping and variation of constants give
$$
 y(t)=J_d(2t)-\int_0^t J_0(2(t-u)) f(u)\,du,\qquad
 -\frac{d}{dt}\|\psi\|^2=2 f(t)y(t).
 \tag{1}
$$
For a difference state and difference source the same work identity holds with both factors replaced by differences. An admissible evolution is contractive. Over any interval with common prescribed rate the square roots of two absorbed amounts differ by at most the norm of the initial difference, by the triangle inequality in $L^2(2\gamma\,dt)$ and contractivity.

The reference source and field are
$$
 f_0(t)=\frac{d}{2t}J_d(2t),\qquad y_0(t)=\frac12 J_d(2t).
$$
For $\Re p>0$ write $R=\sqrt{p^2+4}$ with positive real part and $r=(R-p)/2$. The Laplace transform of $J_d(2t)$ is $r^d/R$, from the free tridiagonal resolvent (its decaying spatial ratio is $-ir$). Since $r'=-r/R$, integration in $p$ gives the transform $r^d/2$ of $f_0$, proving (1) with $y_0$. The source is integrable at both ends by the power series and [fixed-order asymptotics](https://dlmf.nist.gov/10.17). In the interaction picture on $-\pi\le k\le\pi$ the final amplitude is
$e^{-idk}-(-i)^d\widehat f_0(0^+-2i\cos k)=e^{-idk}-e^{-id|k|}/2$,
where the hat denotes the Laplace transform. Squaring and averaging in $k$ gives norm squared $3/4$ and hence loss $1/4$.

The rate $d/t$ at zero is used only for this comparison. Replacing it by 8 up to $d/8$ changes the state there by at most
$\int_0^{d/8}(d/t-8)|y_0(t)|\,dt=O(e^{-c_1d})$
by contractive propagation and $|J_d(2t)|\le t^d e^{t^2/(d+1)}/d!$. Under any common admissible continuation this changes the final loss by exponentially little.

## 3. Which envelopes can be used

Use a fixed finite interval $[a,0)$ with $a<0$ and set
$$
 x=-d^2/t,\qquad \theta_d(x)=2t-d\pi/2-\pi/4,\qquad
 z=2\sqrt{\pi t}\,y,\qquad v=\frac{2\sqrt\pi\,t^{3/2}}d f .
$$
Use subscript zero for the reference. With the reference before $a$, subtraction in (1) gives exactly
$$
 z(x)=z_0(x)-\int_a^x
 \frac{K(t(x)-t(u))}{\sqrt{x-u}}\,(v(u)-z_0(u))\,du,
 \qquad K(l)=\sqrt l\,J_0(2l).
 \tag{2}
$$
Indeed $dt/dx=t^2/d^2$ and $t(x)-t(u)=t(x)t(u)(x-u)/d^2$. The work multiplied by $d$ is $(2\pi)^{-1}\int z v\,dx$. In particular an admissible rate $(d/t)b(x,\theta_d)$ gives $v=b z$.

In the complex envelope convention use
$$
 Z_0(x)=e^{-ix/4},\qquad c=\tfrac12 e^{-i\pi/4},\qquad
 I h(x)=\frac1{\sqrt\pi}\int_{-\infty}^x\frac{h(u)}{\sqrt{x-u}}\,du.
$$
Take a smooth complex source perturbation $h$ starting at $a$, with envelope
$$
 F=Z_0+h,\qquad Z=Z_0-c I h .
 \tag{3}
$$
Only the perturbation is integrated. The letters $F,Z$ below always denote the full source and field in this normalization.

**Realization lemma.** We may prescribe $v=\Re(e^{i\theta_d}F)$ on an initial subinterval. On the rest, wherever $q=\Re(\overline Z F)>0$ throughout the closed interval, we may use a deterministic bounded nonnegative $b(x,\theta)$ so that uniformly up to $0$,
$$
 z=\Re(e^{i\theta_d}Z)+o(1),\qquad
 d\,(\text{work on either subinterval})\longrightarrow
 \frac1{4\pi}\int q(x)\,dx .
 \tag{4}
$$
All envelopes are fixed as $d\to\infty$ and smooth through the endpoints. The work in (4) is the change in squared norm with a minus sign. On the initial subinterval the scaled squared norm of the difference from the reference at its right end tends to
$-(4\pi)^{-1}\int\Re(\overline{Z-Z_0}\,h)\,dx$.
This is a statement about a prescribed source on that subinterval. We remove the need to use it physically in §6.

**Proof.** Write the real multiplier as a Fourier series in $e^{i\theta}$. To give $b\Re(e^{i\theta}Z)$ the first harmonic $\Re(e^{i\theta}F)$ choose its coefficients
$$
 b_0=|F|^2/q,\qquad b_2=(F-b_0 Z)/\overline Z.
$$
Here $b_0>0$ and $|b_2|^2=b_0^2-|F|^2/|Z|^2<b_0^2$. Use
$$
 b=b_0(1-|\kappa|^2)/|1-\kappa e^{2i\theta}|^2,\qquad
 \kappa=b_2/b_0 .
$$
The series is uniformly absolutely convergent because the ratio is bounded away from one by compactness. The rate is set using the designed envelope, without a measurement of the quantum state.

For clarity, the uniform averaging argument is as follows.

* $z_0=\Re(e^{i\theta_d}Z_0)+O_a(d^{-2})$. To see uniformity, $W=\sqrt{\pi t}J_d(2t)$ solves $W''+4W=(d^2-1/4)W/t^2$. With $D=d^2-1/4$, substitute $\cos(2t-d\pi/2-\pi/4+D/(4t))$. The residual is bounded by $D/(2t^3)+D^2/(16t^4)$. The error and its derivative vanish at infinity for each $d$ by the fixed-order asymptotic. Integrate backwards with the free sine kernel of magnitude at most $1/2$ and iterate. The bound is half the integrated residual times $\exp(D/(2t))$, which gives the assertion for $t\ge d^2/|a|$ after replacing $D$ by $d^2$ in the phase.
* $K$ is bounded and equals $\cos(2l-\pi/4)/\sqrt\pi+O(\min(1,l^{-1}))$ for $l>0$. The resulting error in (2) on bounded inputs is $O_a(1/d)$ by $l\ge d^2(x-u)/a^2$. The primitive of each nonzero harmonic $e^{im\theta_d(u)}$ on any subinterval is $O_a(1/(|m|d^2))$ by integration by parts since the phase speed increases. With a piecewise smooth amplitude and the factor $(x-u)^{-1/2}$ this is $O(1/d)$ for each fixed harmonic, by separating the last $d^{-2}$ and integrating by parts elsewhere.
* Insert $\Re(e^{i\theta_d}Z)$ into the equation, with the prescribed source before the switch and the multiplier after it. In the cosine product only the first harmonic survives to leading order. The surviving integral is $\Re(e^{i\theta_d} c I h)$. Truncating the uniformly convergent series first justifies the argument for all harmonics. This gives a uniform $o(1)$ residual. The error satisfies a Volterra inequality with kernel bounded by $C(x-u)^{-1/2}$, whose $j$-fold iterate on 1 is at most $(C\sqrt{\pi |a|})^j/\Gamma(1+j/2)$ by beta integration. This proves the field estimate. Ordinary averaging of the product $zv$ gives (4). Apply the same averaging to (1) for the difference state to obtain the last assertion. This proves the lemma.

## 4. Arbitrarily large gain for a free envelope source

Let $h$ vary in $C_c^\infty((-\infty,0);\mathbb C)$. Define
$$
 J(h)=\int_{-\infty}^0(\Re(\bar Z F)-1)\,dx .
$$
We show $\sup J(h)=+\infty$. This assertion alone would not suffice under the sign constraint.

Reverse the variable, $u(t)=h(-t)$ for $t>0$, extended by zero for $t\le0$. Use $\widehat u(\omega)=\int e^{-i\omega t}u(t)\,dt$. Expansion of (3) gives
$$
 J(h)=\Re\int_0^\infty\overline{u(t)}g(t)\,dt-Q(u),
 \quad g(t)=e^{it/4}-\bar c I_{0+}(e^{i\,\cdot/4})(t),
 \quad Q(u)=\frac1{4\pi}\int_0^\infty|\widehat u(\omega)|^2\omega^{-1/2}\,d\omega .
 \tag{5}
$$
Here $I_{0+}$ starts at zero. Indeed reversing turns the retarded operator into a future integral. Its multiplier, after an exponential cutoff tending to one, is $c(0^+-i\omega)^{-1/2}$. The real part is $1/(2\sqrt\omega)$ on the positive half-line and zero on the other. Plancherel with the cutoff and dominated convergence give (5). The linear term uses the adjoint, hence $\bar c$ and the past integral.

If $J$ were bounded above, scaling and phase rotation in (5) would bound the absolute linear functional by a constant times $\sqrt{Q}$. By Riesz representation on the closure of the Fourier restrictions there would exist $b$ with $\int_0^\infty |b|^2\omega^{-1/2}\,d\omega<\infty$ such that
$$
 \int_0^\infty\overline u\,g\,dt
 =\int_0^\infty\overline{\widehat u(\omega)} b(\omega)\omega^{-1/2}\,d\omega .
$$
Test with $u(t)=e^{-\bar p t}$ on $t>0$, $\Re p>0$. Smooth compact cutoffs converge in $L^1$ and $L^2$ and therefore in the weighted Fourier norm, using the first norm below frequency one and the second above. The time pairing converges since $g=O(1+\sqrt t)$. Taking the Laplace transform yields
$$
 \int_0^\infty\frac{b(\omega)\omega^{-1/2}}{p-i\omega}\,d\omega
 =\frac{1-\bar c/\sqrt p}{p-i/4}
 =\frac1{\sqrt p(\sqrt p+\bar c)} .
 \tag{6}
$$
The left side is analytic off the ray $i[0,\infty)$ by Cauchy–Schwarz on compact sets. Continue the right side there with $-3\pi/2<\arg p<\pi/2$. At $p=-r+i/4$ as $r\downarrow0$, $\sqrt p\to-\bar c$ and the right side has a simple pole in this one-sided continuation. But Cauchy–Schwarz bounds the left side by
$$
 \|b\|_{L^2(\omega^{-1/2}d\omega)}
 \left(\int_0^\infty\frac{\omega^{-1/2}\,d\omega}{r^2+(\omega-1/4)^2}\right)^{1/2}
 =O(r^{-1/2}).
$$
This contradiction proves the assertion.

### 4.1. Constructive cross-check by finitely many frequencies

There is also a direct proof of the unbounded supremum which specifies a family of probes. Fix $m$ distinct numbers $r_j\in[1/2,1]$ and take
$$
 u(t)=\sum_{j=1}^m d_j e^{-(\epsilon+i r_j^2)t}\qquad(t>0).
$$
First keep $\epsilon>0$ fixed. As in the cutoff argument for (6), both terms in (5) are approximable arbitrarily closely by smooth compactly supported probes inside $(0,\infty)$. We compute with the exponentials and then take $\epsilon\downarrow0$ for fixed $m,d_j$.

The Laplace formula on the right of (6), evaluated at $\epsilon-i r_j^2$, gives the limiting linear term
$\Re\sum_j \bar d_j i/[r_j(r_j+i/2)]$.
The limiting quadratic form has matrix
$$
 \frac1{4\pi}\int_0^\infty
 \frac{d\omega}{\sqrt\omega\,(\omega+r_j^2)(\omega+r_k^2)}
 =\frac1{4r_j r_k(r_j+r_k)}.
$$
The absolute value of each Fourier factor is bounded by $1/(\omega+r_j^2)$ for $\omega\ge0$, giving dominated convergence. Substitute $\omega=y^2$ and use partial fractions, taking the continuous diagonal limit. Thus with $v(t)=\sum_j d_j e^{-r_j t}/(2r_j)$ the limiting objective is
$$
 2\Re\langle v,i e^{-it/2}\rangle-\|v\|_2^2
$$
on this finite span in $L^2(0,\infty)$, with the pairing conjugate-linear in $v$. The test function in the pairing is bounded and each basis function is integrable.

Use the real basis $v_j$ with Laplace transforms
$$
 V_j(z)=\frac{\sqrt{2r_j}}{z+r_j}\prod_{\ell<j}\frac{z-r_\ell}{z+r_\ell}.
$$
Simple partial fractions place these in the span, and the zeros at the earlier rates give orthogonality to earlier basis vectors. Their norms are one by Plancherel on the imaginary axis since all product factors have modulus one there. Choosing $v=\sum_j i V_j(i/2)v_j$ maximizes the displayed quadratic objective and gives
$$
 \sum_{j=1}^m |V_j(i/2)|^2=\sum_{j=1}^m \frac{2r_j}{r_j^2+1/4}\ \ge\ \frac85 m .
$$
For each fixed $m$ choose sufficiently small positive $\epsilon$ and then smooth cutoffs to approach this value. No conditioning bound uniform in $m$ is needed. In particular this argument supplies the smooth $h$ used below independently of the slit continuation.

## 5. Restoring positive work

Fix the free perturbation $h$ from §4 and $q=\Re(\bar Z F)$. We describe the auxiliary construction on $[a,0]$, with $a=-T-1$ and $T$ sufficiently large. The main interval is $[-T,0]$. For small $\delta>0$ we will add a field $w$ and source $p$ satisfying $w=-c I p$. The construction makes the new power positive **pointwise** on the main interval, with almost the original integral.

### 5.1. Choosing the slow amplitude

Given $0<\eta<1$, choose a smooth positive function $A$ on the main interval with
$$
 A(-T)=A(0)=\eta,\qquad q_*(x):=q(x)-(A(x)^2/2)'>0.
 \tag{7}
$$
Here $T$ can be fixed independently of $\eta$. To construct it, fix $L>0$ with $q=1$ and $h=0$ on $x\le-L$ by choosing $-L$ before the perturbation. Increase $T>L$ so that $H(x)=\int_{-T}^x(q-1/2)$ is positive on $[-L,0]$ and large there. Subtract from $H$ a nondecreasing smooth function $B$ vanishing up to $-L$ and reaching $H(0)$ at zero, keeping $H-B\ge0$. For example take $B(x)=H(0)\chi(x)$ where $\chi$ is smooth, zero up to $-L$, strictly below one before zero, nondecreasing and linear of positive slope near zero with $\chi(0)=1$. This works for large $T$ because $H(0)-H(x)\le C|x|$ on $[-L,0]$ while $1-\chi(x)\ge c_2|x|$ there. Now use $A=(\eta^2+2(H-B))^{1/2}$. Then $q_*=1/2+B'$ and
$$
 \int_{-T}^0 q_*\,dx=T+J(h).
 \tag{8}
$$
Extend $A$ smoothly to have compact support and be zero near and to the left of $a$. Such an extension exists for each fixed $\eta>0$, using a cutoff in a small neighborhood on the left of $-T$. All envelope extensions to the right of zero are immaterial by causality.

### 5.2. Fast harmonics

Put $\varphi=x/\delta^4$ and use a finite sum
$$
 w=\delta^{-1}\sum_{k=1}^{5}a_k(x,\delta)e^{ik\varphi},
 \quad a_1=A,\qquad
 p=-c^{-1}D^{1/2}w,\qquad D^{1/2}w=(Iw)' .
$$
The $a_k$ will be smooth, polynomial in $\delta$ with smooth compactly supported coefficients vanishing near and to the left of $a$. The beta integral gives $I D^{1/2}w=w$. Uniformly on $[a,0]$,
$$
 p=-2i\delta^{-3}\sum_{k=1}^5\sqrt k\,a_k e^{ik\varphi}
    -\delta\sum_{k=1}^5 k^{-1/2}\partial_x a_k\, e^{ik\varphi}
    +O(\delta^5).
 \tag{9}
$$
Indeed the Fourier multiplier of $D^{1/2}$ is $(i\xi)^{1/2}$ with the causal branch, obtained by exponential regularization. At $K=k/\delta^4$, expand $(i(K+\xi))^{1/2}$ through first order in $\xi$. On $|\xi|\le K/2$ the remainder is bounded by $C K^{-3/2}|\xi|^2$. The complement contributes arbitrarily small inverse powers by smooth compact support. Inverting and multiplying by $-c^{-1}\delta^{-1}$ gives (9), including the real negative derivative term.

We claim that $a_k$ for $k\ge2$ can be chosen $O(\delta)$, with the same order for all fixed derivatives, to make
$$
 \Re\big(\overline{Z+w}(F+p)\big)=q_*(x)+O(\delta)
 \quad(-T\le x\le0).
 \tag{10}
$$
Here are the cancellation details. In the leading term of (9) put $a_0=\delta Z$ in the field factor but give this mode zero multiplier in the source. After multiplying the power by $\delta^4$, the expression through degree four in $\delta$ is the expansion of
$$
 \Re\left[
 \overline{\left(\delta Z+\sum_{k=1}^5 a_k e^{ik\varphi}\right)}
 \left(-2i\sum_{k=1}^5\sqrt k\,a_k e^{ik\varphi}
       +\delta^3 F-\delta^4\sum_{k=1}^5 k^{-1/2}\partial_x a_k e^{ik\varphi}\right)
 \right].
 \tag{11}
$$
The mean of the first product with the purely imaginary diagonal multiplier vanishes identically. Thus the zero Fourier coefficient through degree four is $\delta^4(q-AA')$. The constant-in-$\delta$ angular polynomial vanishes as well.

At order $j=1,2,3,4$, add to the $a_{m+1}$ terms $\delta^j b_{j,m}(x)$ for $1\le m\le j$. The change at order $j$ in the positive Fourier coefficient of index $m$ in (11) is precisely
$$
 -i(\sqrt{m+1}-1) A\, b_{j,m}.
$$
Only interaction with the leading first harmonic enters. There are no higher indices to fix at this order. In fact each positive-index mode $k$ in either factor costs at least $k-1$ powers of $\delta$, and index zero costs at least one. A difference of indices $m$ therefore costs at least $m$. Each multiplier displayed above is invertible since $A\ge\eta$. Cancel all these coefficients successively, with negative ones canceled by reality. The resulting smooth coefficients on the main interval can be extended by smooth cutoffs as for $A$ (the formula holds on a neighborhood since $A$ stays positive there). This proves (10).

On the preparatory interval $[a,-T]$ we need only the integrated power for the perturbation. Regardless of those smooth extensions,
$$
 \int_a^{-T}\Re(\bar w p)\,dx=-\eta^2/2+o(1).
 \tag{12}
$$
In (9) the diagonal leading terms have zero real part. Each off-diagonal leading term has size at most $O(\delta^{-3})$ including the field factor, since at least one coefficient is $O(\delta)$. Integration by parts against a nonconstant harmonic gains $\delta^4$, including the endpoint terms. In the derivative product only $-AA'$ survives in the limit, giving (12). All these limits hold for fixed slow data and fixed positive $\eta$.

## 6. Removing the auxiliary source and concluding

Use (4) with $F+p,Z+w$ for fixed small $\delta$ and $\eta$. On $[a,-T]$ prescribe its real oscillatory source as in that lemma. This defines an auxiliary state only. On $[-T,0)$ choose the nonnegative multiplier there using (10), valid since $q_*\ge1/2$. Call the auxiliary absorbed amount on this latter interval $L_{\rm aux}$. Equations (4), (8) and (10) give
$$
 \lim_{\delta\downarrow0}\lim_{d\to\infty}d L_{\rm aux}
 =\frac{T+J(h)}{4\pi}.
$$
At $x=-T$ the auxiliary state differs from the matched state by $\Delta\psi$. The free perturbation $h$ and its field correction vanish on the entire preparatory interval. Thus the last assertion of the realization lemma and (12) give
$$
 \lim_{\delta\downarrow0}\lim_{d\to\infty}d\|\Delta\psi\|^2
 =\eta^2/(8\pi).
$$
Use the actual matched state up to $-T$ and then the **same** nonnegative rate as for the auxiliary state. Its absorbed amount on this last interval is at least
$(\sqrt{L_{\rm aux}}-\|\Delta\psi\|)_+^2$
by (1). The reference alone absorbs $T/(4\pi d)+o(d^{-1})$ on this interval by averaging. Replace the initial singularity as in §2, which has exponentially small effect. The resulting actual rate is 8 at first, then $d/t$ until $t=d^2/T$, then $(d/t)b(x,\theta_d(x))$. It is deterministic, nonnegative and locally integrable. The auxiliary source is absent throughout this actual experiment.

Taking the lower limit in $d$ for each fixed construction, then sending $\delta\downarrow0$, gives
$$
 \liminf_{d\to\infty}d(P_d^*-1/4)
 \ \ge\
 \left(\sqrt{(T+J(h))/(4\pi)}-\eta/\sqrt{8\pi}\right)_+^2
 -T/(4\pi).
$$
Finally $\eta\downarrow0$ with $T,h$ fixed leaves $J(h)/(4\pi)$. By §4 this exceeds any prescribed constant for a suitable fixed $h$. No estimate uniform in the size of that choice or in either of the auxiliary small parameters is required. This proves the claimed divergence.
