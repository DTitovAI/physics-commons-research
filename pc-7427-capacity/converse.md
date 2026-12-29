# An energy converse on the whole line under a mean constraint

This chapter uses the notation, solution and local estimates of [the whole-line proof](line.md), with zero real diffusion in (L1). The extension here concerns **arbitrary** bandlimited launches. No distributional approximation by Gaussian launches is used.

## 1. Statement

Let $S(f)\in\mathbb C^n$ be the optical output before detector noise, with raw slots defined by symmetric truncation at each integer as in §6 of the line proof. Let $Y=S(f)+\sigma Z$ with independent standard complex Gaussian detector noise, $\sigma>0$. All launch randomization is independent of both noises. For every finite $P$,
$$
 \limsup_{n\to\infty}\ 
 \sup_{\mathbb E\|f\|_2^2\le nP}
 \frac{1}{n}I(f;Y)
 \le \log(1+(P+v)/\sigma^2).                                      \tag{U1}
$$
Logs in this chapter are natural. Fano's inequality and data processing give the same converse for operational capacity. This is an upper bound, with no assertion of equality. The formula has the same shape as the earlier energy bound with positive filtering. Here the propagation equation has no real part in front of its second derivative. In particular a bound on integrated gradient dissipation from attenuation is unavailable.

We fix $f$ and put $M=\|f\|_2^2$ throughout the local estimates. All constants below are independent of $f,M,n$ and the position of each interval, with dependence on the fixed channel allowed. Optical expectation at fixed $f$ is denoted by $\mathbb E_f$.

## 2. Reaching the relevant scales uniformly in the input

We need the following refinements to §§2–6 of the line proof. We give the dependence on the input explicitly. Length in the rescaled coordinate $x$ and length in $t$ differ by the fixed factor $\pi$. In this section bounds incorporating constant factors refer to either coordinate.

Consider a cutoff experiment of circumference $B$ as in §2 of the line proof, centered at any point, with deterministic launch $f$ or zero. For any fixed probability exponent $d$ all the estimates (L5)–(L9) for these experiments have **uniform constants** provided
$$
                  \log B\ge C_d(1+M).                             \tag{U2}
$$
Indeed the uncut initial data in scaled variables have $L^2$ norms of all fixed derivatives and suprema of all fixed derivatives bounded by $C_j\sqrt M$ by the launch bandwidth. After cutoff the same holds with $C_j\le\exp(C(j+1)\log(j+2))$ by the Gevrey bounds. It also holds after a smooth low pass at any scale in §3 by its uniformly bounded kernel mass. Therefore the *total* initial integral of the second-order density $e$ for each of those low passes and for the entire finite field is at most $C(M+M^2+M^3)$. This fits every starting window test in §3 since the smallest window is at least $K_d(\log B)^3$. Increasing $C_d$ suffices. This is the only change in the proof of (L5). For (L7) the normalized initial squared derivative of order $k=2m(B)$ is at most $\exp(C(k+1)\log(k+2))M/B$. For (L4) the initial mass is at most $CM$. All stochastic constants are independent of $f$. The weighted comparison (L9) now has the same uniformity for comparable volumes satisfying (U2).

It follows by the nested comparison in §6 that, on every unit cell, the root mean square $C_zL^2$ difference of the line from its centered cutoff experiment is at most $C_L B^{-L}$ for any prescribed fixed $L$ provided $\log B\ge C_L(1+M)$. The same estimate holds for other cells within a fixed sufficiently small central fraction of that experiment. Choose $d$ large before the constant in (U2), use the bound on the entire inner fraction in (L9), use (L4) on the bad paths and sum over dyadic doublings. Equality of centered limits follows from the construction in §6. These are estimates on mathematical approximations. No physical block or guard interval of exponential size is being charged to the code.

## 3. Local mass through the final propagation distance

For an interval $I$ of length $s\ge1$ let $T=2+M+s$. We claim
$$
 \mathbb E_f \int_I |U(1,t)|^2\,dt
 \le \int_{I^{+g}} |f(t)|^2\,dt+vs+C T^{3/4},\qquad g=T^{3/4}, \tag{U3}
$$
where $I^{+g}$ extends the two ends by $g$. This estimate retains the launch coefficient one, even for launches concentrated in a single slot.

Take $B$ dyadic with $\log B$ between $C_*T$ and $C_*T+1$ in the centered cutoff experiment. Use §2 with fixed sufficiently large exponents, for instance root mean square accuracy $B^{-3}$ and the stopped estimates with failure probability at most $C B^{-16}$. The constant $C_*$ is chosen to handle both. On the good event, throughout the link, the lowest window scale of §3 of the line proof satisfies $R\asymp T^3$ and its low pass $w$ at frequency $N=R^{3/4}$ satisfies on $J=I^{+g}$
$$
 \|w''\|_2+\|w\|_6^3\le C\sqrt R,\qquad
 \|U_B-w\|_2\le C\sqrt R N^{-2},\qquad
 \|\partial_t(U_B-w)\|_2\le C\sqrt R N^{-1}.                     \tag{U4}
$$
Here $U_B$ is written in physical units and $w$ is rescaled accordingly. The bounds on $w$ follow since $J$ is covered by a bounded number of $R$-cells. For the last bound, the dyadic argument for (L6) with one derivative costs $F$ on a shell of frequency $F$. The sum is bounded by a constant times $\sqrt R\sum_{F\gtrsim N} F^{-1}(F/N)^{2/3}$ on dyadic shells, as required. In particular the last two bounds in (U4) are $O(T^{-3})$ and $O(T^{-3/4})$.

Take $0\le\chi\le1$ equal to one on $I$, supported in $J$, with $|\chi'|\le C/g$. Set $Y_B(z)=\int\chi^4 |U_B|^2$. On the good event, integration by parts and absorption of the cutoff derivative give
$$
 \|\chi w'\|_2^2
 \le 2\|\chi^2 w\|_2\|w''\|_{L^2(J)}
       +4\|\chi'w\|_2^2
 \le C\big((1+\sqrt{Y_B})T^{3/2}+g^{-2}T^{5/3}\big).
$$
In the last term we used $\|w\|_{L^2(J)}^2\le |J|^{2/3}\|w\|_{L^6(J)}^2$. The only spatial flux in the drift of $Y_B$ has absolute value at most
$$
 Cg^{-1}\sqrt{Y_B}\|\chi \partial_t U_B\|_2
 \le C(1+Y_B^{3/4}) .
$$
The quartic term contributes zero. The noise drift is $v\int\chi^4\le v(s+2g)$, exactly in the original units since the driver has point variance rate $v$ throughout $J$. The martingale has mean zero after stopping, with bracket rate at most $C Y_B$.

To make the use of the good event precise, stop upon reaching any localized energy threshold of §3 of the line proof. Up to this stopping time (U4) holds, including by continuity at the stop. For $A=\sup_{z\le1}\mathbb E_f Y_B(z\wedge\tau)$ the stopped identity gives
$$
 A\le \int_J |f|^2 +v(s+2g)+ C(1+A^{3/4}).
$$
It first gives $A\le CT$, then the claimed leading terms with remainder $CT^{3/4}$. On the exceptional paths the **unstopped** final mass contributes at most $C B\, B^{-8}$ by Cauchy–Schwarz and (L4). Finally §2 gives an error at most $C(1+s)^{1/2} B^{-3}$ in root mean square $L^2(I)$ from removing the cutoff experiment, absorbed in (U3). All estimates are uniform also for very large $M/s$.

## 4. The cost of the distant field in sharp receive slots

Two estimates are useful. We first control the size of a single slot by a polynomial and then get a sharp energy coefficient after discarding a small subspace.

**Polynomial control.** Uniformly in the slot $j$,
$$
     (\mathbb E_f|S_j(f)|^2)^{1/2}\le C(1+M)^2.                    \tag{U5}
$$
Use the stationary zero-launch field, whose sharp slot has bounded second moment by §6 of the line proof. For the difference field $V$ use the dyadic groups of (L12). For groups of index $h\le H=\lceil C_1(1+M)^2\rceil$ use (U3) and Cauchy–Schwarz with the sinc row directly. Each group contributes at most $C(1+\sqrt M\,2^{-h/2})$ in root mean square. This includes a separate bounded central interval at the cost $C(1+\sqrt M)$. For $h>H$ use (L11)–(L12) with $\log B$ within one of $\sqrt h$, taking $C_1$ sufficiently large for (U2) with the fixed exponent required there. Indeed the comparison with zero uses exactly the same localized driver and the initial discrepancy is confined to the cutoff patch. Thus the constants in (L12) are uniform and for large $h$ the bound is at most
$$
 Ce^{-\sqrt h}+C\sqrt M\,2^{-h/2}\exp(C h^{3/5}+\sqrt h/2),
$$
summable with the indicated polynomial dependence. All these estimates include partial outer groups. This proves (U5). It does not require a fourth moment of a *random* launch energy.

**Distant part of the optical vector.** Now put $T=2+n+M$, $G=T^{3/4}$ and $J=[-G,n+G]$. The near part is the vector of the $n$ sinc pairings with $\mathbf1_J U(1)$. The far part is the optical vector minus this near part. Partition the receive positions consecutively into chunks of length $l=\max(1,\lfloor n^{1/4}\rfloor)$ with a possible shorter last chunk. Let $\Pi$ project off the vector $((-1)^j)$ on each chunk. Its codimension $q=\lceil n/l\rceil$ is independent of the launch. On a chunk, for $j,j'$ in that chunk the corresponding far kernels after removal of signs differ by
$$
 \frac{\sin(\pi t)}{\pi}
 \left(\frac{1}{t-j}-\frac{1}{t-j'}\right).
$$
On a far shell at distance between $r$ and $2r$ from $[0,n]$, $r=2^kG$, $k\ge0$, its absolute value is at most $Cl/r^2$. The root mean square contribution of that shell to the difference of signed observations is at most $Cl r^{-3/2}(\sqrt M+\sqrt r)$ by Cauchy–Schwarz and (U3) on each of the two components. Common outer truncations can be used. For the difference field this follows from (L12), and for the stationary part shifting the end of a truncation by any fixed number of slots costs a vanishing amount by the finite cell moment. The order here fixes $n,f$ before removing the outer truncation.

Subtracting the signed mean on each chunk, each residual has root mean square at most $Cl(G^{-1}+\sqrt M G^{-3/2})\le ClT^{-5/8}$. The total expected residual energy is $O(n^{1/4})$ since $T\ge n$. The near vector has energy at most the local field energy by orthonormality of the sinc rows. Applying (U3) with $s=n+2G$ and then the triangle inequality in mean square gives
$$
 \mathbb E_f\|\Pi S(f)\|^2
 \le M+vn+C(2+n+M)^{3/4}.                                      \tag{U6}
$$
Here the square-root cross term is $O(T^{1/2}n^{1/8})$. The interval $J$ used for this estimate can depend on $M$. The projection applied to the actual observations is fixed.

## 5. Information and rare messages

Use orthonormal coordinates of $\Pi$ and $1-\Pi$, with $r=n-q$. The receiver noises are independent in these coordinates. For the first $r$ slots (U6), Jensen's inequality and the maximum-entropy bound give
$$
 I(f;\Pi Y)\le
 r\log\!\left(1+\frac{n(P+v)+C(2+n+nP)^{3/4}}{r\sigma^2}\right)
$$
for $r>0$. For the remaining slots the conditional information is bounded above by the sum of their unconditional output cross entropies against a reference density minus $q\log(\pi e\sigma^2)$. To see this, use the product reference law conditionally on $\Pi Y$, upper-bound conditional information by the expected divergence to this law, and use convexity to condition further on the optical field in the first argument of the divergence. The remaining detector noise stays independent. This avoids any use of unconditional second moments in the discarded subspace.

Use complex scalar density $\pi^{-1}(1+|z|^2)^{-2}$. Its expected negative log is at most
$$
 \log\pi+2\mathbb E\log(1+C n(1+M)^4+ \sigma^2)
 \le C_\sigma+2\log(1+n)+8\log(1+nP)
$$
by (U5), conditioning on $f$ and applying Jensen twice. Hence the omitted information is $O_{P,\sigma,v}(n^{3/4}\log(2+n))=o(n)$, uniformly over all laws obeying the mean budget. Together the bounds prove (U1).

If a launch event has probability $p>0$, its contribution to mutual information after revealing its indicator is bounded per slot by $p\log(1+(P/p+v)/\sigma^2)+o(1)$. This follows by the same estimates with budget $P/p$. The error after multiplication by $p$ tends to zero uniformly in $0<p\le1$ by $p^{1/4}\le1$ and boundedness of $p\log(1/p)$. The indicator itself costs at most $\log 2$ per block. Thus codewords with total energy above $An$ can be separated at a rate cost tending to zero as $A\to\infty$. This conclusion does not remove a short high-power pulse present in **every** codeword.

## 6. Scope

For $P=1$ and $v=\sigma^2=10^{-3},10^{-4}$, the resulting upper bounds in bits are $\log_2(1002)$ and $\log_2(10002)$, respectively. They concern the same unfiltered models as the code in [the coding proof](coding.md). The estimate preserves the leading mass coefficient in the presence of noise of infinite total energy. It does not prove that Gaussian output entropy is attained, that the distributed noise can be subtracted in a converse, or that the particular code achieves capacity.
