# A paired spectral test for a selected vacuum

**PC-141 · [YM-E5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E5/) · Conditional partial result**

A small signed extrapolation of an energy test can miss a low-energy component in the phase of interest. We bound the cost of that cancellation by a second reading of the **whole** test. This gives two different conclusions.

* On any unbounded sequence of resolutions an exponential rate for a squared residual gives a lower bound on the selected spectral edge. With a marker of local mass exponent $\kappa$ and a fit vanishing to order $p$, the divisor of the rate is $2+\kappa/p$. This is sharp even for a single weakly continuous family (§§2–3).
* At all square resolutions the divisor is 2 for a fixed finite span. No local mass exponent is required. We identify exactly which spectral edge this measures (§§4–5). The proof treats cancellation in signed spectral measures.

Section 6 gives sufficient mixed readings for the full vacuum complement. It uses undifferenced vectors, so extra zero modes remain visible. Neither the required bound on the physical hierarchy nor its identification with four-dimensional $SU(2)$ Wilson theory is established.

## 1. Measurements and normalization

Let $X$ be a compact metric space with probability $\nu$ of full support, $*\in X$ a designated point, and $\mu_x$ a weakly continuous family of finite positive measures on $[0,\infty)$. Weak continuity here includes testing by the constant one, so total masses are bounded. There is no division by a phase-dependent mass. Write $D_*=\inf\operatorname{supp}\mu_*$, taking $\inf\varnothing=\infty$.

Use the moving-threshold test from [#6396, part 2](https://github.com/DTitovAI/physics-commons-research/blob/a52f43490fed144f90c3a9fafe848a8954d0ee16/pc-141-ym-e5-short-time/2-comparison.md). Fix $h,d>0$ and for each integer $N\ge1$ put
$$
 K_N(E)=T_N(2e^{h(d-E)/N}-1)^2,\quad M_N=K_N(0),\quad k_N=K_N/M_N,\quad
 g_N(x)=\int k_N(E)\,d\mu_x(E).
 \tag{1}
$$
Here $T_j(\cos u)=\cos(ju)$. For $E\ge d$ we have $0\le K_N\le1$. For $0\le E\le d$ it decreases from $M_N$ to 1. Put
$$
 C=4\sqrt{hd},\quad u(E)=4\sqrt{h(d-E)_+},\quad r(E)=C-u(E),\quad
 L(v)=d-\frac{(C-v)^2}{16h}\quad(0\le v\le C).
$$
Set $r(\infty)=C$. On $[0,d]$,
$$
 \frac{\log K_N(E)}{\sqrt N}\longrightarrow u(E)
 \quad\text{uniformly}.
 \tag{2}
$$
Indeed $K_N=\cosh^2(N\operatorname{arcosh}(2e^{h(d-E)/N}-1))$ there. Use $\operatorname{arcosh}(1+2y)=2\operatorname{arsinh}\sqrt y$ and $|\log\cosh v-v|\le\log 2$ for $v\ge0$. In particular $0\le k_N\le1$. If $D_*<d$, then $g_N(*)=\exp((-r(D_*)+o(1))\sqrt N)$ by restricting to arbitrarily small neighborhoods of the edge and bounding the rest from above.

Fix a real finite-dimensional space $V\subset C(X)$ whose members vanish at $*$. Let $P$ be its orthogonal projection in real $L^2(\nu)$. Use the **squared** residual
$$
 B_N=\|(I-P)g_N\|_2^2
 =\int g_N^2\,d\nu-b_N^\mathsf{T}G^{-1}b_N,\qquad
 b_{Ni}=\int g_N v_i\,d\nu,\quad G_{ij}=\int v_i v_j\,d\nu .
 \tag{3}
$$
Use a basis $v_i$ of $V$. Full support makes $G$ positive definite. The empty fit uses just the first term. The subtracted quantity follows by completing the square. For applications one may replace $B_N$ by a certified upper bound $U^{\rm err}_N$. For example if $H_N\ge\int g_N^2$, any real coefficients $a$ give
$$
 U^{\rm err}_N=H_N-2a^\mathsf{T} b_N+a^\mathsf{T}Ga.
 \tag{4}
$$
With errors bounded by $\eta_H,\eta_b,\eta_G$ in absolute value, Euclidean norm and operator norm, add $\eta_H+2\|a\|\eta_b+\|a\|^2\eta_G$ to the computed expression. This holds for data-dependent $a$ on the same simultaneous error bounds. Section 6 constructs $H_N$ from reflected copies without requiring exact vacuum dominance.

**First missing harmonic.** For the arcsine law in $z\in[-1,1]$, target zero, use $V=\operatorname{span}\{z^2,\ldots,z^{2l}\}$ with even powers, $l\ge1$. Put $a=1/(4(l+1)^2)$ and
$$
 f(z)=\frac{z^2+a(-1)^{l+1}T_{2l+2}(z)}{1+a}.
$$
This fraction lies in $[0,1]$. For $|z|\ge\sqrt a$ use $z^2\ge a$. Otherwise the signed Chebyshev term equals $\cos(2(l+1)\arcsin z)\ge0$, since $|\arcsin z|\le \pi |z|/2$. Extrapolating by $1+2\sum_{j=1}^l(-1)^jT_{2j}$ gives zero by orthogonality. Yet $f(0)=a/(1+a)$, and the squared residual is exactly $f(0)^2/2$. This also tests (3) for genuine responses. At a fixed $N$ put weight $f$ at zero energy and the rest at a zero of $K_N$ above $d$. Then $g_N=f$. This diagnostic changes with the resolution. Section 3 uses one fixed family.

## 2. Arbitrary unbounded resolutions

Assume there is a continuous marker $z:X\to[-1,1]$, $z(*)=0$, for which the following two conditions hold.

1. For every neighborhood $O$ of $*$ there is $c_O>0$ such that $\nu(O\cap\{|z|\le t\})\ge c_O t^\kappa$ for all sufficiently small $t>0$, with the same $\kappa>0$.
2. For some $p>0$ the basis functions satisfy $|v_i(x)|\le A |z(x)|^p$ in a neighborhood of $*$.

The first condition is local in the actual phase space. A bound on the aggregate marker law suffices when $*$ is the unique zero by compactness. With a shared value on several phases one must justify the local bound separately.

**Theorem 1.** For any unbounded set $\mathcal N$ of resolutions, let
$$
 \gamma=\liminf_{N\in\mathcal N,\ N\to\infty}
 \frac{-\log B_N}{\sqrt N},\qquad -\log 0=+\infty.
$$
Then
$$
 D_*\ \ge\ L\!\left(\min\left\{C,\frac{\gamma}{2+\kappa/p}\right\}\right).
 \tag{5}
$$
Any certified nonnegative lower bound on $\gamma$ can replace it. The same implication for nonnegative lower rates holds for varying fits $p_N$ using $\int |g_N-p_N|^2$ in place of $B_N$, provided $|p_N|\le e^{o(\sqrt N)}|z|^p$ on a fixed neighborhood.

**Proof.** The fixed-space fits $p_N=Pg_N$ have uniformly bounded coefficients by (1) and the fixed invertible Gram matrix. Suppose $D_*<d$. Choose $D_*<a<d$. A continuous function between zero and one supported in $[0,a)$ has strictly positive integral at $*$ for a suitable choice. Thus $\mu_x([0,a])\ge b>0$ on a fixed neighborhood $O$ inside the contact region. With $s=\sqrt N$, (2) gives $g_N(x)\ge e^{-(r(a)+\epsilon)s}$ there for every fixed $\epsilon>0$ and all sufficiently large $N$. On the part with
$$
 |z|\le \exp(-(r(a)+3\epsilon)s/p)
$$
the fit has absolute value at most half that lower bound for all large $N$. Integrating the squared difference there gives
$$
 B_N\ge (c_O/4)
 \exp\!\left(-[2(r(a)+\epsilon)+\kappa(r(a)+3\epsilon)/p]s\right).
$$
Let $\epsilon\downarrow0$ and $a\downarrow D_*$. This proves $\gamma\le(2+\kappa/p)r(D_*)$ when $D_*<d$. Inverting gives (5). For $D_*\ge d$ the claim is automatic. Only the original measures were tested for continuity. No modulus for the sequence $g_N$ was used.

**Growing fits can fail.** For uniform $z\in[-1,1]$ and $\mu_z=\delta_0$, take the fit $1-(1-z^2)^m$. The squared residual is at most $\int_0^1 e^{-2mz^2}\,dz=O(m^{-1/2})$. Exponentially growing $m$ in $\sqrt N$ can simulate success with no gap. The contact constant grows as $m$.

## 3. One fixed family attaining the loss in (5)

Fix $\kappa,p>0$ and $D\in(0,d)$ so that $r=r(D)$ satisfies $(2+\kappa/p)r<2C$. Use $X=[-1,1]$ with symmetric law $\nu(|z|\le t)=t^\kappa$, $0\le t\le1$, target zero, $y=|z|^p$ and $V=\operatorname{span}\{y\}$. The same exponent will hold with any fixed enlargement satisfying the contact condition with this $p$.

Put mass $\lambda=1/4$ at $D$, masses $w_i y+\delta_i(z)$ at $A_i=D/(i+1)$ for $i\ge1$, and the balance at $d$, where $w_i=2^{-i-3}$. We construct continuous functions with $|\delta_i|\le w_i y$. The measures are then probabilities, continuous even in total variation by uniform summability. The selected edge is $D$.

Write $\Delta_N(a)=k_N(a)-k_N(d)>0$ for $a<d$. Its logarithm divided by $\sqrt N$ tends to $-r(a)$. We choose $N_j=s_j^2$ successively with $s_0=1$ and the $s_j$ strictly increasing powers of two. At step $j$ omit the subscript $N_j$ on $\Delta$ and set
$$
 \delta_j(z)=
 -\sum_{i<j}\delta_i(z)\frac{\Delta(A_i)}{\Delta(A_j)}
 -\min\left\{\frac{w_j y}{2},\frac{\lambda\Delta(D)}{\Delta(A_j)}\right\}.
 \tag{6}
$$
Choose $s_j\ge j^2$ so large that
$$
 U=\sum_{i<j}w_i\frac{\Delta(A_i)}{\Delta(A_j)}\le w_j/2,\qquad
 U+\lambda\frac{\Delta(D)}{\Delta(A_j)}
 \le 2^{-j}e^{-(C+1)s_{j-1}}.
$$
This is possible because each numerator has strictly larger exponential decay rate than the denominator. Then $|\delta_j|\le w_j y$ and its uniform norm is at most the second right side. Once chosen the functions never change.

At order $N_j$ use the fit $y\sum_i w_i\Delta(A_i)$. Subtraction leaves precisely
$$
 k_{N_j}(d)+
 \left(\lambda\Delta(D)-\tfrac12 w_j y\Delta(A_j)\right)_+
 +\sum_{i>j}\delta_i(z)\Delta(A_i).
 \tag{7}
$$
The first term has exponent $-C$ on scale $s_j$ and the last is bounded in absolute value by $e^{-(C+1)s_j}$. The positive part has height $\exp((-r+o(1))s_j)$. Its width in $y$ is $2\lambda\Delta(D)/(w_j\Delta(A_j))=\exp((-r+o(1))s_j)$ since $r(A_j)\to0$ and $j/s_j\to0$. This interval has mass equal to that width to the power $\kappa/p$. Consequently the squared error exponent is at least $(2+\kappa/p)r$, even after taking the infimum over fits. Theorem 1 supplies the opposite inequality. This proves sharpness of a guarantee required to hold for arbitrary unbounded subsequences. It makes no claim that every sparse sampling schedule loses this factor.

The example uses bounded energies. For instance the measures can be realized by a diagonal nonnegative Hamiltonian on a countable basis, with the square roots of the masses as vector entries and a separate vacuum. All levels carrying mass are positive. No identification with gauge fields is intended.

## 4. A support lemma for signed short-time tests

The functions in (1) vary with the resolution. The usual positive-measure argument for their lower growth bound fails after taking a signed linear functional. We need the following exact replacement.

**Lemma.** If $\sigma$ is a finite real signed measure on $[0,\infty)$ and $D_\sigma=\inf\operatorname{supp}|\sigma|$, then
$$
 \limsup_{n\to\infty}\frac1n
 \log\left(1+\left|\int K_{n^2}\,d\sigma\right|\right)=u(D_\sigma),
 \qquad u(\infty)=0 .
 \tag{8}
$$
All sufficiently large integer $n$ are used.

**Proof.** The part $E\ge d$ is bounded. Push the restriction $E<d$ forward under $u(E)$ to a signed measure $\rho$ on $(0,C]$. This change is injective. For $w$ near zero put
$$
 A(w)=\operatorname{arsinh}\left(w\sqrt{(e^{w^2}-1)/w^2}\right),\qquad
 H(u,z)=\exp\left(\frac4{z^2}\left[A(uz/4)-uz/4\right]\right).
$$
Choose the square root taking value one at zero. Since $A(w)=w+O(w^3)$, $H$ is analytic at zero in $z$ with value one, on a disk uniform in $0\le u\le C$. The double-angle formula gives
$$
 4K_{n^2}(E)=2+e^{n u}H(u,1/n)+e^{-n u}/H(u,1/n).
$$
The first and last terms on the right are bounded. Expand $H=1+\sum_{j\ge1} h_j(u)z^j$, with $|h_j(u)|\le A_0 B^j$ uniformly by Cauchy's estimate. For $v\le u$ define
$$
 J(u,v)=\sum_{j\ge1}h_j(u)\frac{(u-v)^{j-1}}{(j-1)!}.
$$
Its absolute value is at most $A_0 B e^{B(u-v)}$. For $n>B$,
$$
 e^{nu}H(u,1/n)=e^{nu}+\int_{-\infty}^u e^{nv}J(u,v)\,dv .
$$
This is ordinary integration of each exponential moment, justified by the displayed bound. The integral below zero is uniformly $O(1/(n-B))$ with constant depending on $C,A_0,B$. Fubini thus gives
$$
 4\int K_{n^2}\,d\sigma=\int_{[0,C]} e^{nv}\,d\tau(v)+O(1),
 \qquad
 d\tau(v)=d\rho(v)+\left(\int_{[v,C]}J(u,v)\,d\rho(u)\right)dv .
 \tag{9}
$$

For every $b\ge0$, $\tau$ vanishes on $(b,C]$ exactly when $\rho$ does. One direction follows from triangularity. For the other, let $M=\sup_{0\le v\le u\le C}|J(u,v)|$. If $\tau$ vanishes there, on the rightmost interval $I=(c,C]$ of length less than $1/(1+M)$ inside $(b,C]$ we have $|\rho|(I)\le M |I|\,|\rho|(I)$. This forces zero. Repeat from the right, retaining the right endpoint of each subsequent interval, until reaching $b$. This also accounts for atoms.

For clarity, the elementary moment fact used next works for signed real measures. Push $\tau$ forward by $y=e^v$ to $\xi$ on $[1,e^C]$, with moments $m_n$. If $\limsup n^{-1}\log(1+|m_n|)\le b$, the series $\sum_{n\ge0}m_n z^{-n-1}$ is analytic on $|z|>e^b$. It agrees with $\int(z-y)^{-1}d\xi(y)$ first near infinity and hence in both nonreal half planes outside that disk. On the real interval $(e^b,\infty)$ the series takes real values. Integrating minus the imaginary part at height $\epsilon$ divided by $\pi$ against any continuous test of compact support in that interval yields zero in the limit by analytic continuation. By the Poisson approximate identity and finiteness, the same limit is the integral of the test against $\xi$. Thus $\xi$ vanishes there. The reverse growth bound follows by total variation. The bounded error in (9) cannot alter a nonnegative rate defined with $1+|\cdot|$. This proves (8), including empty support below $d$.

## 5. Exact threshold at all square orders

Let $V$ be fixed as in §1. Define
$$
 D_V=\sup\{a\ge0:\ x\mapsto\mu_x(f)\text{ belongs to }V
    \text{ for every real } f\in C_c([0,a))\}.
$$
Functions are extended by zero. This definition concerns the complete phase dependence below $a$. It gives $D_V\le D_*$ because evaluating the continuous functions in $V$ at $*$ gives zero. Full support makes equality in $L^2$ sufficient for equality of those continuous functions.

**Theorem 2.** With $B_N$ as in (3),
$$
 \boxed{
 \limsup_{n\to\infty}n^{-1}\log\!\left(1+M_{n^2}\sqrt{B_{n^2}}\right)=u(D_V).
 }
 \tag{10}
$$
Equivalently,
$$
 \min\{C,\tfrac12\liminf_{n\to\infty}(-\log B_{n^2})/n\}
       = r(D_V).
$$
Thus a certified lower rate $\gamma$ for the squared residual at all square orders gives $D_*\ge L(\min(C,\gamma/2))$. This is exact for the edge $D_V$. In general the selected phase can have a higher edge. Neither a marker mass estimate nor a contact order is needed.

**Proof.** For each real unit vector $w\perp V$ in $L^2(\nu)$ form the finite signed measure $\sigma_w=\int w(x)\mu_x\,d\nu(x)$. Its total variation is uniformly bounded by $\sup_x\mu_x([0,\infty))$ by Cauchy–Schwarz. It vanishes below $D_V$ by testing continuous compactly supported functions. The left norm inside (10) equals
$\sup_{w\perp V,\ \|w\|=1}|\int K_{n^2}d\sigma_w|$.
Monotonicity on $[0,d]$ and the bound above $d$ give the upper growth bound uniformly in $w$. If $D_V<d$, take $D_V<a<d$. Choose $f$ in the definition at $a$ for which the continuous reading lies outside $V$. Its normalized projection onto $V^\perp$ gives one fixed $w$ with $\sigma_w(f)\ne0$. Formula (8) gives a lower growth rate at least $u(a)$. Let $a\downarrow D_V$. For $D_V\ge d$ the upper bound already gives equality. The second formula follows from (2) and $\log(1+e^x)=\max(x,0)+O(1)$.

This result explains the sparse example. There $D_V\le D$ and $r(D)=r$, so at all square orders the lower rate for the squared residual cannot exceed $2r$. The larger sparse rate in §3 is possible on that very same family. A bound only along the good subsequence cannot be inserted into (10).

## 6. From mixed reflected readings to the whole complement

Here are sufficient inputs for the **direct continuum** route. No nondegeneracy of the zero eigenspace is assumed.

Use one physically identified hierarchy as in [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). Assume its mixed readings disintegrate over $X$ as above. For strictly time-ordered positive-time word sums $A,B$ suppose the phase readings are translation invariant and satisfy
$$
 S_x((\Theta A)\tau_T B)=\langle v_x(A),e^{-TH_x}v_x(B)\rangle,\qquad
 S_x(A)=\langle\Omega_x,v_x(A)\rangle,\qquad v_x(1)=\Omega_x .
$$
Here $H_x\ge0$ is self-adjoint, $\Omega_x$ is a unit invariant vector and the inner product is linear on the right. Reflection includes adjoints and reversal of order. Assume these operations on finite sums and the required separated products exist with finite mixed norms. Use positive time translates so that the products and their reflected copies have separated insertions. Interpret linear combinations termwise before disintegration.

Choose a family of words $A_i$ whose images together with the vacuum span a dense subspace in the **full** selected Hilbert space, with nonzero vacuum complement. For each one use $A=A_i-c_i1$ with any fixed scalar $c_i$. Require weak continuity of its positive energy measures
$$
 d\mu_x(E)=e^{-tE}\langle v_x(A),P_{H_x}(dE)v_x(A)\rangle,\qquad t>0.
$$
For example continuity of the reflected pairings at $t+j$ for integers $j\ge0$ suffices. Indeed, pushing forward by $e^{-E}$ gives continuous moments of all orders on the compact interval $[0,1]$. Polynomial density gives weak continuity there. The limiting measures have no mass at the added point zero, so this implies weak continuity on the energy half-line as well, by removing a small neighborhood of that point.

With $T_N(2y-1)=\sum_{j=0}^N c_{Nj}y^j$, form
$$
 U_N=\frac{1}{\sqrt{M_N}}\sum_{j=0}^N c_{Nj}e^{dhj/N}
     \tau_{t/2+hj/N}A,\qquad W_N=(\Theta U_N)U_N .
$$
Then $S_x(W_N)=g_N(x)$ by the spectral theorem. The added time differences in this single square use only $[t,t+2h]$. Translate $W_N$ as a whole to a positive-time word sum $Y_N$. At any allowed $T>0$,
$$
 H_N(T)=S((\Theta Y_N)\tau_T Y_N)
 \ \ge\ \int |S_x(Y_N)|^2\,d\nu=\int g_N^2\,d\nu .
 \tag{11}
$$
Split off the invariant line spanned by $\Omega_x$ on each side. The remainder is nonnegative by the positive semigroup, including any further zero modes. Independent draws of the two phases would instead produce the square of a mixed mean. Equality in the large-$T$ limit is unnecessary. In particular (4) with (11) has the correct direction without assuming the conclusion.

For polynomial fits the other inputs are moments of a calibrated marker $z(x)$, alone or times $g_N(x)$. They may be supplied independently. One sufficient way to get them from the same hierarchy uses a positive-time word $Z$ with real mean $z$ and **only for this marker** assumes
$$
 P_{\ker H_x}v_x(Z)=z(x)\Omega_x \quad \nu\text{-almost everywhere}.
$$
This holds for a scalar marker in each phase. More generally append a translated $Z$ to a fixed earlier sum $U$, written after translation as $\Theta P$ with $P$ at positive times. The integrated absolute error in replacing $S_x((\Theta P)\tau_T Z)$ by $S_x(U)z(x)$ is at most
$$
 \left[S((\Theta P)P)
 \left(S((\Theta Z)\tau_{2T}Z)-\int z^2\,d\nu\right)\right]^{1/2}.
$$
Project the right vector off $\Omega_x$ and apply Cauchy–Schwarz twice. The second factor under the root tends to zero by spectral convergence and domination. Iterate for any fixed number of factors, taking the last separation to infinity first, with earlier positions fixed, and using $|z|\le1$. Thus the moments have an iterated reading. A numerical use at finite separations requires independent error bounds. Neither these separations nor the extra separation in (11) are claimed to fit within the time window of the one square.

**Full-complement consequence.** Suppose the same $d,h>0$ and $\gamma_0>0$ work for every member of the total family. At all square orders suppose that for each member there is a fixed finite span as in §1 and certified upper bounds $U^{\rm err}_{n^2}$ on (3) such that
$$
 \liminf_{n\to\infty}-n^{-1}\log U^{\rm err}_{n^2}\ge\gamma_0 .
 \tag{12}
$$
In (12) the upper bound can come directly from (4) and (11). Each member may have its own onset, fit space and separations. Then
$$
 \ker H_*=\mathbb C\Omega_*,\qquad
 0<L(\min(C,\gamma_0/2))\le
 \inf\sigma(H_*|_{\Omega_*^\perp})<\infty .
 \tag{13}
$$
Indeed each $v_*(A_i)-c_i\Omega_*$ has zero spectral projection on $[0,L)$ by Theorem 2, since time damping is strictly positive. Taking the vacuum inner product forces $c_i=S_*(A_i)$, so the tested vectors are total in the complement. The bounded spectral projection vanishes there. Nontriviality and self-adjointness give a finite infimum. For arbitrary unbounded orders the same argument works with (5), assuming its hypotheses and a common positive resulting lower edge. A differencing factor killing energy zero would invalidate the uniqueness step.

Take the mesh limit first at each allowed fixed physical period for each fixed word, resolution and arrangement of offsets, then the prescribed volume limit and any required separated-point limits in the identified hierarchy. Only then take any separation limits used for marker moments and the sequence of resolutions. Availability of the square time arrays in that limit needs justification in a physical application. No estimate here exchanges the order of limits, bounds the amplification of independent raw errors, or makes the signed subtractions in (3) numerically cheap.

## 7. What the subtraction can do

Use the arcsine phase law and a transfer model with vacuum, one level $D\in(0,d)$ and, for $z\ne0$, a multiplication operator on $L^2([0,d/2],d\sigma)$ for uniform probability $\sigma$. Let $A$ interchange the vacuum and $v_z=e_D\oplus z{\bf1}$ in the sense $A=|v_z\rangle\langle\Omega|+|\Omega\rangle\langle v_z|$. Let the marker be $zI$. At zero drop the last summand. These bounded insertions with semigroup propagation give continuous word readings by expansion. The vacuum together with one positive-time translate of $A$ applied to it is total at zero. Absorb that translation into $t$ below. The damped law is
$$
 \mu_z=e^{-tD}\delta_D+z^2 e^{-tE}\sigma(dE).
$$
Every nonzero phase has edge zero. For $V=\operatorname{span}\{z^2\}$ the entire low continuum term is removed and
$$
 B_N=e^{-2tD}k_N(D)^2
 \left(1-\frac{(\int z^2)^2}{\int z^4}\right)
 = e^{-2tD} k_N(D)^2/3 .
$$
Thus the dense formula recovers $D$ exactly. In this example (11) is exact at every allowed separation. In each ordered term of the translated square the first insertion sends the vacuum to the excitation space, propagation stays there and the second insertion returns to the vacuum line. Thus $v_z(Y_N)=g_N(z)\Omega_z$. Marker insertions act by scalars, so the terms in (3) need no cluster limit here. In contrast the uncorrected mixed test has zero decay exponent. By [#9980, §8](https://github.com/DTitovAI/physics-commons-research/blob/f30d920d046dd9e2a7c6f12dda1340067e496a4e/pc-141-ym-e10-marker-order/proof.md), the minimum weighted mean of $z^2$ with normalized squares of polynomials of degree at most $l$ is $\sin^2(\pi/[4(\lfloor l/2\rfloor+1)])$. Hence these positive weights with $\log(l+1)=o(\sqrt N)$ also leave zero decay exponent, by restricting the continuous part to any fixed interval next to zero. The paired test uses additional data.

In contrast, replace $z^2$ by $z^4$ while keeping the same fit space. The designated gap is unchanged but $D_V=0$. This is a sufficient test. Extra marker directions can matter. With no further physical input the estimates do not establish (12) for Wilson theory. The full problem and YM-E5 remain open.

