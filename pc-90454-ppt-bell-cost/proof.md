# Exact vanishing-error PPT dilution on the dephased Bell line and all maximizers at fixed fidelity

Denis Titov (DTitovAI), Independent researcher

## 1. Result and relation to previous work

Let $P$ be the projector onto $(|00\rangle+|11\rangle)/\sqrt{2}$ and let $Q$ be the corresponding minus projector. Set $\rho_q=(1-q)P+qQ$, $0\le q=1-F\le1/2$. Write $C(q)=(\ln 2)E_{C,\mathrm{PPT}}(\rho_q)$ in natural units. Both the channel and its partial-transpose conjugate must be CPTP. The error tends to zero in trace norm on the entire output block.

We address the rank-two part of Question 1 of [PC-90454](https://github.com/OpenRSI-Foundation/physics-commons/issues/3591). Every two-element Bell support reduces to this one by a local Pauli and simultaneous conjugate basis changes. [Qian and Yu, #4142](https://github.com/OpenRSI-Foundation/physics-commons/issues/4142) proved spectral dependence for $0<q\le1/16$ and the leading small-$q$ asymptotics. We adopt their [Section 2 generating polynomial](https://github.com/QingyunQian/OpenProblemHunter/blob/777df7d1b944481e5f48c8a156a8696d8876ce9d/problems/PC-090454-ppt-spectrum/proof.md). Our contribution is the sharp extremal potential on two branches and the matching realization by positive polynomials. Section 7 certifies a gap exceeding 0.0293269 ebits at $F=3/4$. Section 8 proves that the dephased spectra are the **only maximizers** at every fixed $1/2<F<1$, extending the comparison to that entire interval and to every support of size three or four. The exact isotropic cost and a general formula for nonbinary spectra remain open here.

Use the **parameter** convention
$$
 K(s)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-s\sin^2\theta}},\qquad
 E(s)=\int_0^{\pi/2}\sqrt{1-s\sin^2\theta}\,d\theta.
$$
Put
$$
 b(m)=\tfrac12-E(m)/\pi,\quad
 p(s)=b'(s)=\frac{K(s)-E(s)}{2\pi s}
 =\frac1{2\pi}\int_0^{\pi/2}\frac{\sin^2\theta\,d\theta}{\sqrt{1-s\sin^2\theta}},
$$
$$
 J(m)=2\int_0^m\frac{p(s)}{\sqrt{s}}\,ds
 =\frac{2[E(m)-(1-m)K(m)]}{\pi\sqrt m},\qquad
 L(m)=\int_0^m p(s)K(1-s)\,ds.
$$
Use endpoint limits. The expression for $J$ follows by first integrating in $s$ and then integrating $\sin\theta\arcsin(\sqrt m\sin\theta)$ by parts. All integrals converge. In particular $p(0)=1/8$, and the singularity of $K$ at 1 is logarithmic, by comparison at the upper endpoint with $(1-s+u^2)^{-1/2}$.

**Theorem.** Put $q_*=\tfrac12-1/\pi$. Then
$$
\boxed{
\begin{array}{ll}
 C(q)=\ln2-L(m),&q=b(m),\quad 0\le q\le q_*,\\
 C(q)=L(m),&q=(1-J(m))/2,\quad q_*\le q\le1/2 .
\end{array}}
$$
Each equation determines $m\in[0,1]$ uniquely. Indeed $b,J,L$ increase strictly, $J(1)=2/\pi$, and $L(1)=\tfrac12\ln2$ as shown below. At $F=3/4$ the second branch gives $m\simeq0.7630353891$ and **about 0.349598946 ebits per copy**. The formula is exact independently of numerical evaluation.

## 2. A disk comparison function

Write $B(y)=\tfrac12\ln(1+y^2)$ for real $y$. For $0<s<1$, set $a_s=\sqrt s/(1+\sqrt{1-s})$. In the right half of the unit disk take
$$
 T_s(z)=\Re\int_0^z\frac{2\,du}{\sqrt{4u^2+s(1-u^2)^2}},
$$
with positive root on the real interval. Extend evenly across the imaginary axis. The polynomial has roots $\pm ia_s,\pm i/a_s$. The primitive is single valued in the right half-disk with continuous boundary values since the branch points there are simple. It is conjugation symmetric.

On the positive imaginary radius the value is zero up to $a_s$. Beyond it the derivative in $y$ equals $2/\sqrt{4y^2-s(1+y^2)^2}$. Indeed on the right bank the root becomes positive imaginary after the first zero (the imaginary part of the radicand for $z=\epsilon+iy$ has positive linear coefficient for $0<y<1$). Hence reflection is harmonic across the axis outside the slit. On the open slit the inward derivative on either bank is positive, giving a positive distributional Laplacian. The endpoints are removable for subharmonicity by continuity.

For $z=re^{i\theta}$ in the first quadrant the complex logarithmic derivative of the primitive, meaning $z$ times its derivative, is
$$
 R_s(z)=(1+s(z-z^{-1})^2/4)^{-1/2}.
$$
Its imaginary part is nonnegative for $r<1$, by the sign of $(r^2-r^{-2})\sin(2\theta)$ and continuation from the positive axis. Thus $\partial_\theta T_s=-\Im R_s\le0$. On the unit arc $R_s=(1-s\sin^2\theta)^{-1/2}$ is real. The constant boundary value is $T_s(1)=K(1-s)$, using $u=e^{-v}$ then $\tanh v=\sin\theta$. Consequently $0\le T_s\le K(1-s)$ by the half-disk boundary values. Each circle has a maximum at its positive point.

Set
$$
 A_m(z)=\int_0^m p(s)[T_s(z)-K(1-s)]\,ds,\qquad |z|\le1.
$$
This is a continuous subharmonic function harmonic off $[-ia_m,ia_m]$ with zero boundary values. The assertions at $m=1$ follow also from uniform convergence. It is even, conjugation symmetric and radially maximal, i.e. $A_m(z)\le A_m(|z|)$. Along the real interval
$$
 A_m(0)=-L(m),\quad A_m'(0+)=J(m),\quad A_m'(1-)=b(m).
$$
For these one-sided derivatives use $4r^2+s(1-r^2)^2\ge s$ and dominated convergence.

**Contact with the obstacle.** For $0<y<1$ put $x=4y^2/(1+y^2)^2$. Integrating the nonnegative axis derivatives by Tonelli gives almost everywhere
$$
 \frac{d}{dy}A_m(iy)=\frac{2}{1+y^2}\int_0^{\min(m,x)}
                 \frac{p(s)}{\sqrt{x-s}}\,ds .
$$
The full Abel integral equals
$$
 \int_0^x\frac{p(s)}{\sqrt{x-s}}\,ds
 =\frac1\pi\int_0^{\pi/2}\sin\theta\,\operatorname{atanh}(\sqrt{x}\sin\theta)\,d\theta
 =\frac{1-\sqrt{1-x}}{2\sqrt{x}}=\frac y2 .
$$
The first equality follows by integrating in $s$ in the defining formula for $p$. The second follows by parts and $\int_0^{\pi/2}(1-x\sin^2\theta)^{-1}d\theta=\pi/(2\sqrt{1-x})$ by the tangent substitution. At $x=1$ take monotone limits after scaling $s=xv$. Thus $A_m(iy)-B(y)$ is nonincreasing on $0\le y\le1$, with
$$
 A_m(iy)\le B(y)-L(m),\qquad \text{equality for } |y|\le a_m .
 \tag{1}
$$
At $m=1,y=1$ this gives $L(1)=B(1)$.

Extend by $A_m(z)=\ln|z|+A_m(1/z)$ outside. For $m<1$ the interior radial derivative on the circle is
$$
 d(\theta)=\int_0^m\frac{p(s)}{\sqrt{1-s\sin^2\theta}}\,ds\le
 \int_0^1\frac{p(s)}{\sqrt{1-s}}\,ds=\tfrac12 .
$$
The exterior derivative equals $1-d(\theta)$, so the jump is nonnegative. This proves global subharmonicity, including $m=1$ by uniform approximation. Radial maximality and (1) extend globally by reciprocity.

## 3. Converse, including the second branch

For an admissible output $\omega_n$ produced from Schmidt rank $M=2^{\lceil rn\rceil}$, contractivity of the transposed channel gives $\|\omega_n^\Gamma\|_1\le M$ since the input partial transpose is swap divided by $M$. As in Qian and Yu use
$$
 g(z)=\operatorname{Tr}\omega_n(P+zQ)^{\otimes n},\quad
 U(z)=n^{-1}\ln|g(z)/g(1)|,\quad q_n=g'(1)/(ng(1)).
$$
The coefficients are nonnegative. The effects for $g(1)$ and $g'(1)/n$ have norm at most one (support test and mean count on that support). Hence $g(1)\to1$, $q_n\to q$. The operator $(P+iyQ)^\Gamma$ is a swap times a diagonal matrix with entries $(1\pm iy)/2$. Consequently
$$
 U(z)\le0\quad(|z|\le1),\qquad U(iy)\le B(y)-\ell_n,\qquad
 \ell_n=\ln2-(\ln M)/n+(\ln g(1))/n.
$$
In particular $\ell_n\to(1-r)\ln2$. These estimates use the physical output without partially transposing an approximation error.

If $\ell_n\ge L(m)$, comparison with $A_m$ on the circle and the slit gives $U\le A_m$ throughout the disk by the maximum principle. At 1 equality holds, hence $q_n\ge b(m)$ by the left derivative.

If $\ln2-\ell_n\le L(m)$, instead compare
$$
 V(\xi)=U((1-\xi)/(1+\xi))+\ln|1+\xi|-L(m)
$$
with $A_m$. This is a scaled logarithm of the modulus of a polynomial plus a constant, including at $-1$ by cancellation of the denominator. On the circle $V\le\ln2-\ell_n-L(m)\le0$ since the fractional transformation maps the circle to the imaginary axis and $|1+\xi|\sqrt{1+|(1-\xi)/(1+\xi)|^2}=2$ there. On the slit the transform has modulus one so $V(iy)\le B(y)-L(m)$. Comparison gives $V\le A_m$ with equality at zero, hence $1-2q_n\le J(m)$.

A rate strictly below the first formula for $q<q_*$ permits a slightly **larger** $m$ in the first comparison for all large $n$, a contradiction. A rate strictly below the second for $q_*\le q<1/2$ permits a slightly **smaller** $m$ in the second comparison and yields the other contradiction. At $q=1/2$ nonnegativity suffices.

## 4. The transformed extremizer

For the second branch put
$$
 D_m(z)=L(m)+\ln|(1+z)/2|+A_m((1-z)/(1+z)).
$$
Reciprocity of $A_m$ removes the singularity at $-1$, giving the equivalent expression with $z$ replaced by $-z$. This proves evenness and global subharmonicity. Conjugation symmetry and $D_m(z)=\ln|z|+D_m(1/z)$ follow directly. We have
$$
 D_m(1)=0,\quad D_m'(1-)=(1-J(m))/2,\quad
 D_m(iy)=B(y)-(\ln2-L(m)).
$$
For $t=\tan(\theta/2)$ its boundary value at $e^{i\theta}$ is $L(m)+A_m(-it)-B(t)$. It is nonpositive, even and $\pi$-periodic, decreasing weakly from 0 to $\pi/2$ in angle by (1).

We check radial maximality, which need not be preserved by substitution in general. Inside the disk $D_m$ is harmonic off the imaginary diameter. Indeed the fractional map sends the interior to the right half-plane, crossing the unit circle just on this diameter. Decompose $D_m$ as the Poisson integral of its boundary values plus its Green potential with logarithmic singularities of positive weight. This decomposition follows by applying the disk Green formula on increasing concentric disks, using continuity for the boundary integrals and monotone convergence for the negative Green kernels. The Poisson integral is maximal at angle zero on every circle. Folding by period $\pi$ gives the kernel $P_r(\theta)+P_r(\theta+\pi)=2P_{r^2}(2\theta)$, even and decreasing on the half-period. After adding a constant to the data, integrate their superlevel arcs and those of the kernel. The overlap of two centered arcs is largest when their centers coincide.

For the Green terms pair poles at $iy,-iy$ by symmetry. Their sum is
$$
 \ln\left|\frac{z^2+y^2}{1+y^2z^2}\right|.
$$
At fixed $r<1$ the squared quotient increases with $\cos(2\arg z)$ because denominator squared minus numerator squared equals $(1-r^4)(1-y^4)\ge0$. A pole at 0 would be radial. The same maximum therefore holds for the Green part. Reciprocity extends the assertion to all radii.

## 5. From potentials to probability generating polynomials

Use $W=A_m$ on the first branch and $W=D_m$ on the second. In either case $W(1)=0$, $W'(1-)=q$ and
$$
 W(iy)\le B(y)-\ell,\qquad \ell=\ln2-C_{\rm formula}(q).
$$

We give the approximation details because weak convergence of zeros alone does not imply convergence of derivatives at a corner. The Riesz measure $\mu=\Delta W/(2\pi)$ is a conjugation-symmetric probability. Indeed the circular mean as a function of log radius is convex, its right derivative is the enclosed mass by Jensen's formula, and $W(z)-\ln|z|$ has a finite limit at infinity by reciprocity. Its measure has finite $\ln^+|\zeta|$ moment, by the same formula integrated from radius 1 to infinity (the mean minus log radius has a finite limit). The canonical potential
$$
 v(z)=\int\ln\frac{|z-\zeta|}{\max(1,|\zeta|)}\,d\mu(\zeta)
$$
differs from $W$ by a constant. Their difference is harmonic on the plane by the Riesz decomposition, and $v-W$ is bounded above since $v\le\ln(1+|z|)$. Thus $v$ has the radial maximum property.

By [Bergweiler–Eremenko, Theorem 1](https://arxiv.org/abs/1409.4640) there are polynomials $f_n$ with positive coefficients whose normalized zero measures converge weakly to $\mu$. Index by their degrees $n$ along a sequence tending to infinity (powers are allowed). Normalize $f_n(1)=1$. Let $v_n$ be the associated canonical potentials.

* $v_n\to v$ in local $L^1$. Truncate the log singularity from below on each compact disk. The truncated kernels are bounded continuous including $\zeta=\infty$, with uniformly vanishing integrated truncation error by local integrability of the planar logarithm.
* If $z_n\to z$ on the sphere, then $\limsup (v_n(z_n)-\ln^+|z_n|)\le(v-\ln^+|\cdot|)(z)$. The kernel after subtracting $\ln^+|z|$ is bounded above and upper semicontinuous on both spherical variables, including the value $-\infty$ at the double infinity. Apply weak convergence to the product with the moving point mass. At infinity the right hand side is $-\int\ln^+|\zeta|\,d\mu$, also the continuous limit by the circular mean formula and reciprocity.
* For every real $x>0$, $v_n(x)\to v(x)$. For the lower bound take the disk of radius $\epsilon<x/2$ centered at $x-\epsilon$. Its entire average is at most $v_n(x)$ by positivity of the polynomial coefficients and monotonicity on the positive axis. Pass to the limit and then shrink the disk. Consequently $n^{-1}\ln|f_n|=v_n-v_n(1)$ converges to $W$ on that axis.

In log radius the real functions $n^{-1}\ln f_n(e^t)$ are convex. At each fixed $0<x<1$ the derivatives converge to $xW'(x)$ by the two secant bounds, since $W$ is smooth there on the positive ray. Choosing $x_n\uparrow1$ sufficiently slowly by a diagonal sequence and setting
$$
 G_n(z)=f_n(x_n z)/f_n(x_n)
$$
gives $G_n'(1)/n\to q$, $n^{-1}\ln f_n(x_n)\to0$ and
$$
 \sup_{y\in\mathbb R}\{n^{-1}\ln|G_n(iy)|-B(y)\}\le-\ell+o(1).
 \tag{2}
$$
Indeed take any sequence of near maximizers, extract a spherical limit and use the second bullet with $z_n=ix_ny_n$. The change in $\ln^+|iy_n|$ caused by the tilt is at most $|\ln x_n|$, and $B(y)-\ln^+|y|$ extends continuously at infinity.

## 6. Operational achievability

For each $n$ distribute the coefficient of $z^j$ in $G_n$ uniformly over binary strings $e$ of weight $j$, obtaining probabilities $p_e$. Form $\Omega_n$ by mixing tensor products of $P,Q$ according to these strings. All pair marginals equal $\rho_{q_n'}$ with $q_n'=G_n'(1)/n\to q$. Define $\widehat p(x)=\sum_e p_e(-1)^{e\cdot x}$. Direct partial transposition gives a swap times a diagonal matrix with entries $2^{-n}\widehat p(a\oplus b)$ for computational strings $a,b$. Its modulus is diagonal and PPT. Thus $|\Omega_n^\Gamma|$ is feasible as the transposed positive majorant in the $\kappa$ program and has trace $\sum_x|\widehat p(x)|$.

By expanding each binary factor,
$$
 H(t)=(1+t)^n G_n((1-t)/(1+t))=\sum_x\widehat p(x)t^{|x|}.
$$
By exchangeability the signs agree within each weight. Therefore the sum of absolute coefficients is exactly $\sum_x|\widehat p(x)|$. Each coefficient is bounded by the unit-circle maximum. There $(1-t)/(1+t)=iy$ and $|1+t|=2e^{-B(y)}$. Equation (2), with continuity at $t=-1$, gives
$$
 \sum_x|\widehat p(x)|\le(n+1)\,2^n e^{-n\ell+o(n)}.
$$

Finally use [Parentin and Ganardi, *All about entanglement cost*, v1](https://arxiv.org/abs/2612.27193v1), equations (11), (23), (24) of the paper, in particular Theorem 2. The broadcast inequality gives
$$
 n C(q_n')\le(\ln2)E_\kappa(\Omega_n)\le\ln\sum_x|\widehat p(x)|.
$$
The ordinary vanishing-error cost is lower semicontinuous by (23), so $C(q)\le\liminf C(q_n')\le\ln2-\ell$. This uses the broadcast theorem for arbitrary states, including rank-deficient ones. It does not assert that $\Omega_n$ itself approximates the tensor power. No catalyst is required in the conclusion. The two endpoints are also immediate by preparing Bell pairs or a separable mixture. This completes the matching upper bound.

## 7. Strict spectrum dependence at the requested benchmark

We also obtain the following **separate** application at $F=3/4$, beyond the high-fidelity interval of #4142. With $\iota=(3/4)P+(1/4)(I-P)/3$ the bounds in ebits are
$$
 E_{C,\mathrm{PPT}}(\iota)<0.320272,\qquad
 0.3495989460<E_{C,\mathrm{PPT}}(\rho_{1/4})<0.3495989461 .
$$
In particular the gap exceeds $0.0293269$. We do not identify the optimal isotropic rate.

### A finite certificate that bounds the asymptotic cost

Put $D=(I-P)/3$ and let $W_+,W_-$ be the symmetric and antisymmetric projectors divided by their respective ranks $3,1$. The coefficients of $P^\Gamma,D^\Gamma$ in this basis are $(3/2,-1/2)$ and $(1/2,1/2)$, respectively. For a block of length $n$ draw a number $k$ of $D$ factors according to probabilities $x_k$, uniformly permuting the factors in $P^{\otimes(n-k)}\otimes D^{\otimes k}$. Its partial transpose has signed total weights $h_i$ in sectors with $i$ minus factors, where
$$
 \sum_i h_i t^i = 2^{-n}\sum_k x_k(3-t)^{n-k}(1+t)^k .
$$
The weights are traces in sectors, already including multiplicities. Put $M=\sum_i |h_i|$. A sufficient test is
$$
 2^j\sum_i\binom ij |h_i|\ \le\ M\binom nj\qquad (0\le j\le n).
 \tag{3}
$$
This is a coefficientwise comparison after $t=1+u$, so $H_+(r)=\sum|h_i|r^i\le M((1+r)/2)^n$ for every $r\ge1$.

Take $b$ independent blocks and **then uniformly permute all $N=bn$ pairs** by matching local permutations. The partial transpose now has sector weights $v_i$ given by the signed polynomial to power $b$, uniform within each sector in the normalized Werner basis. Its single-pair marginal before transposition is unchanged. Thus $|v_i|r^i\le H_+(r)^b$. For $i\le N/2$ simply use $|v_i|\le M^b$. For $N/2<i<N$ minimize at $r=i/(N-i)$, and for $i=N$ let $r\to\infty$. Writing $\alpha=i/N$ gives
$$
 |v_i|\le M^b\,2^{-N}\exp(N[-\alpha\ln\alpha-(1-\alpha)\ln(1-\alpha)])
 \quad(i>N/2).
$$

Let $p_i=\min(i/N,1/2)$ and $Y_i=((1-p_i)W_++p_i W_-)^{\otimes N}$. These states are PPT, since the single-pair partial transpose has $P$ weight $1/2-p_i$ and complementary weight $1/2+p_i$. At $i\le N/2$ the $i$th sector of $Y_i$ has probability at least $1/(N+1)$ since $i$ is a mode of the binomial law with parameter $i/N$. The same mode estimate gives $\binom Ni\ge\exp(N[-\alpha\ln\alpha-(1-\alpha)\ln(1-\alpha)])/(N+1)$ at all $i$, including the endpoints by continuity. Thus for every $i$ its weight in $(N+1)M^bY_i$ dominates $|v_i|$.

It follows that $Y=(N+1)M^b\sum_{i=0}^N Y_i$ dominates both signs of the partial transpose as operators, since the operators are uniform on each mutually orthogonal sector. Take $S=Y^\Gamma\ge0$ in (11) of Parentin–Ganardi. The trace cost is at most $(N+1)^2M^b$. Apply their (24) and let $b\to\infty$. This proves a rate at most $(\log_2 M)/n$ for the marginal with defect probability $\sum kx_k/n$. In particular (3) does not need the modulus of a single block to be PPT.

### Exact data and reproducibility

In [check.py](check.py), the integer list named x divided by $10^{25}$, extended by zeros through index 80, gives the probabilities for $n=80$. It sums to one with mean 20. The script expands the signed polynomial by integer binomial sums, checks (3) at every index and checks $M^{3125}<2^{80068}$ by cross multiplication. Since $80068/3125=80\cdot0.320272$, this proves the strict isotropic bound. The input list was found by a floating point linear program but its exact verification uses no solver or optimality assertion.

### An independent finite broadcast certificate

To make the benchmark comparison testable even without the tensor argument, the last section of [check.py](check.py) supplies a second, weaker but direct certificate at $n=40$. Use the count of $P$ as in Parentin–Ganardi Lemma S5.1, (S285)–(S286). Put $T_0=2^{40}$, $D_0=10^{24}$,
$$
 (B_0)_{ij}=[t^i]\,(1+t)^{40-j}(3-t)^j .
$$
In the script $X$ is the reversed integer list x40, $Z=|B_0X|+s$ for the nonnegative integer slack vector $s$, and $Y=B_0Z$. The transform $B=B_0/T_0$ is involutive by substitution. The script checks $Y\ge0$, $B_0Y=T_0^2Z$, and $X/D_0$ is a probability vector of mean 30. Thus $x=X/D_0$, $y=Y/(D_0T_0^2)$ satisfy $|Bx|\le By$. The integer cube comparison $(\sum Y_i)^3<2^{40}(D_0T_0^2)^3$ certifies a rate below $1/3$ ebit at the stated fidelity. This is an alternative strict separation at that point.

### Rational enclosure of the dephased value

For clarity we give the series and error bounds used by the script. Set $c_j=\binom{2j}j^2/16^j$, $w_0=0$, $w_j=\sum_{i=1}^j1/(i(2i-1))$. Binomial expansion and the elementary sine integrals give
$$
 p(s)=\sum_{j\ge0} c_j\frac{2j+1}{8(j+1)}s^j,\quad
 J(m)=\sqrt m\sum_{j\ge0}\frac{c_jm^j}{2j+2},\quad
 K(1-s)=\sum_{j\ge0}c_j s^j(\ln(4/\sqrt s)-w_j).
$$
For the last equality, the power series for $K(s)=(\pi/2)\sum c_js^j$ solves $s(1-s)f''+(1-2s)f'-f/4=0$ by its coefficient ratio, and the equation is invariant under $s\mapsto1-s$. Substitution gives the displayed second solution using $c_j/c_{j-1}=(1-1/(2j))^2$ and $w_j-w_{j-1}=1/(j(2j-1))$. It has the correct logarithm and constant at zero. Indeed $K(1-s)=\int_0^\infty(1+s\sinh^2 v)^{-1/2}dv$ by $\tan\theta=\sinh v$. Replacing $\sinh^2 v$ by $e^{2v}/4$ changes this by $O(s\ln(1/s))$ since the arguments under the roots differ by at most $s/2$ and the new integral is $\operatorname{asinh}(2/\sqrt s)$. This matches $\ln(4/\sqrt s)+o(1)$. The two independent solutions above establish the expansion.

Truncate after degree $d=124$. For $J/\sqrt m$ bound the tail by $m^{d+1}/(1-m)$ and compare squares with $1/4$. For $L$ multiply the two indicated series and integrate by total degree, using
$$
 \int_0^m s^k\ln(4/\sqrt s)\,ds=\frac{m^{k+1}}{k+1}
 \left(\ln(4/\sqrt m)+\frac1{2(k+1)}\right).
$$
All terms are nonnegative since $w_j\uparrow 2\ln2$ by the alternating harmonic series. At $0.7<m<0.8$, $p_j\le1/4$, $c_j\le1$, and there are $k+1$ products at degree $k$. Thus the integrated omitted tail is at most $3m^{d+2}/(4(1-m))$. Bound $\ln x$ for $1\le x\le2$ by summing $2\operatorname{atanh}((x-1)/(x+1))$ through exponent 69 with a geometric majorant on the remainder. The resulting rational inequalities bracket the root of $J(m)=1/2$ and, by monotonicity of $L$, give the claimed enclosure in ebits.


## 8. All fidelities and all maximizers at fixed fidelity

**Theorem.** For each fixed $1/2<F<1$, the maximum of the vanishing-error PPT cost over Bell spectra of largest entry $F$ is exactly the formula in Section 1, attained **only** by permutations of $(F,1-F,0,0)$. In particular the strict inequality of Question 2 holds on the entire open interval. This argument is independent of the numerical certificate.

### A four-variable norm and its operational meaning

Label the input projectors $B_j$ for $0\le j\le3$ with $B_0=P$. Label the output Bell projectors $R_j$ so that
$$
 B_j^\Gamma=I/2-R_j.
$$
This is possible because $P^\Gamma$ is half the swap, with a single negative Bell direction, and Pauli translations send that direction to four distinct Bell directions. For complex $t=(t_0,\ldots,t_3)$ define
$$
 L_j(t)=\tfrac12\sum_i t_i-t_j,\qquad
 d(t)=\max_{i\ne j}(|t_i|+|t_j|)/2 .
$$
Consider a permutation-invariant law on $N$ Bell symbols with probability polynomial $f(z)=\mathbb E\prod_{k=1}^N z_{j_k}$, homogeneous of degree $N$. For its diagonal state $\Omega$ the polynomial $H(t)=f(L(t))$ gives the signed type weights of $\Omega^\Gamma$ in the $R$ basis. Variables record the four counts. Define $M=\max_{d(t)=1}|H(t)|$. Then
$$
 M\ \le\ 2^{E_\kappa(\Omega)}\ \le\ (N+1)^8 M .       \tag{4}
$$

For the first inequality let $Y=S^\Gamma$ be any feasible majorant in the $\kappa$ program, necessarily PPT. The absolute values of the diagonal entries of $\Omega^\Gamma$ are bounded by those of $Y$. Thus $|H(t)|\le\operatorname{Tr}Y(\sum |t_i|R_i)^{\otimes N}$. For largest and second largest moduli $u,v$ and maximizing index $j$, the single-copy observable is bounded above by $vI+(u-v)R_j$. The latter has partially transposed operator norm $(u+v)/2$. Transpose against $Y^\Gamma\ge0$ after taking the tensor product of the positive upper bound. This gives $|H(t)|\le\operatorname{Tr}Y\,d(t)^N$.

For the second inequality write $h_k$ for the signed weight at count vector $k$, $s_i=k_i/N$. If $\max s_i\le1/2$, the unit polytorus gives $|h_k|\le M$ by coefficient extraction. The product distribution with single-copy weights $s$ is PPT since its largest weight is at most half. Its mass at type $k$ is at least $(N+1)^{-4}$. Indeed the type at the mean is a mode for these probabilities, directly by factorial ratios or by successively moving surplus counts to deficit coordinates.

If $s_j=\alpha>1/2$, take radius $r\ge1$ in that coordinate and 1 elsewhere. Then $|h_k|\le M((1+r)/2)^N r^{-N\alpha}$. Minimizing as in Section 7 gives $M\,2^{-N}e^{N h(\alpha)}$ with $h$ the natural binary entropy. Choose PPT weights $p_j=1/2$ and $p_i=s_i/[2(1-\alpha)]$ otherwise. The probability of this type under the product of $p$ is its probability under $s$ times $2^{-N}e^{Nh(\alpha)}$. At $\alpha=1$ assign the remaining half to any other symbol and use the limiting bound. Zero counts cause no difficulty.

Sum the resulting PPT products in the $R$ basis, one per type, each scaled by $(N+1)^4 M$. As in Section 7, within each type the weights are uniform, so the sum dominates both operator signs. There are at most $(N+1)^4$ types. Its partial transpose supplies $S$ and proves (4).

### Only one possible contact for a nonbinary spectrum

Let $(1-q,qr_1,qr_2,qr_3)$ be the spectrum, where the $r_i$ sum to one and at least two are positive. Use the polynomials $G_n$ of Section 5 for this $q$. Place the dominant symbol in the zero positions of the binary construction in Section 6, and independently choose each defect label with probabilities $r_i$. The transformed polynomial is
$$
 \sum_j [z^j]G_n(z)\, L_0^{n-j}L_r^j,\qquad L_r=\sum_{i=1}^3r_i L_i .
$$
Here $[z^j]$ extracts a coefficient. Put $a=(L_0+L_r)/2$, $b=(L_0-L_r)/2$. Equivalently
$$
 a=\tfrac12\sum_{i=1}^3(1-r_i)t_i,\qquad
 b=\tfrac12(\sum_{i=1}^3 r_i t_i-t_0).
$$
Both moduli are bounded by $d(t)$, as $a$ averages half-sums of the two other defect coordinates with weights $r_i$, and $b$ averages half-differences.

Define the continuous log envelope away from the common zero by
$$
 \psi(a,b)=\ln|a+b|+W((a-b)/(a+b)).
$$
At $a+b=0$ use reciprocity to swap $a+b$ and $a-b$. Give the common zero value $-\infty$. The upper limit of the normalized log modulus of the transformed polynomial along any converging sequence of points is bounded by $\psi$, by the spherical estimate and the tilt in Section 5. At the common zero this follows directly from the nonnegative coefficients summing to one. The function $\psi$ is symmetric in $a,b$ by evenness of $W$, and scaling both arguments adds the logarithm of the absolute scale.

On $|z|=1$, $\psi(1,z)\le C(q)$ by the imaginary bound. In the disk $\psi(1,z)$ is subharmonic with $\psi(1,0)=0<C(q)$, so it is strictly below $C(q)$ throughout the interior by the strong maximum principle. Scaling and symmetry show on $d(t)=1$ that $\psi(a,b)\le C(q)$, with equality possible only if **both** $|a|=|b|=1$.

All $1-r_i$ are positive. Equality for $a$ forces all nonzero defect coordinates to have a common phase, by equality in the triangle inequality. At least one coordinate with $r_i>0$ must be nonzero, since otherwise $|b|=1$ forces $|t_0|=2$ and hence all other coordinates vanish. Equality for $b$ therefore forces its phase to be the same as that of $a$. It follows that $a=b$, hence **$L_r=0$ at every possible contact**.

### Removing the contact while preserving the marginal in the limit

Append $k_n$ symbols with exactly $\lfloor qk_n\rfloor$ defects, assigning their labels independently with the same $r_i$. Permute all $N=n+k_n$ factors uniformly. The extra transformed factor equals $L_0^{k_n-\lfloor qk_n\rfloor}L_r^{\lfloor qk_n\rfloor}$. Let $k_n/N\to\varepsilon\in(0,1)$. Its limiting per-extra-symbol log modulus has upper bound
$$
 \chi=(1-q)\ln|L_0|+q\ln|L_r|
$$
along moving points, with $\ln0=-\infty$. It is bounded above on the compact surface $d=1$ and equals $-\infty$ at every contact. On an open neighborhood of the contact set $\chi<C(q)-1$. On its compact complement $\psi\le C(q)-\eta$ for some $\eta>0$, by upper semicontinuity. Choosing a sufficiently small **fixed** $\varepsilon>0$ gives
$$
 \sup_{d=1}[(1-\varepsilon)\psi+\varepsilon\chi]<C(q).
$$
The same strict upper bound in the limit applies to $N^{-1}\ln M$ by taking a convergent subsequence of maximizers and using the moving-point estimates. The one-pair marginals converge to the desired spectrum. Now (4), the broadcast bound and lower semicontinuity give strict improvement over $C(q)$ in natural units. No uniform gap as $q$ approaches an endpoint or a defect weight approaches one is asserted. This proves the theorem.

For reference, the minimum at fixed $F$ is attained by the isotropic distribution by averaging local conjugate Clifford rotations fixing $P$ and permuting the other three labels. The value of that minimum remains open here.

