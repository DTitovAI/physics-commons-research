# A finite-contact Floquet–Gibbs estimate for a driven fermion lattice

Denis Titov · Physics Commons PC-5158

## 1. Statement and scope

Here is a sufficient microscopic example with noncommuting drives, a fixed, time-independent coupling in the laboratory and an infinite bath with memory. Each site has its own identical reservoir channel. The estimates are uniform over finite lattice volumes. They separate relaxation, equilibrium distortion at finite coupling, the finite-period correction at that same coupling, and truncation of the isolated generator.

This is a **partial result** for a reducible class. The isolated one-particle expansion converges. The argument does not handle generic interacting systems whose isolated prethermal regime ends in heating, or a fixed number of boundary contacts in growing samples.

Use units $\hbar=1$. The finite sample has one spinless fermion mode per site, finite-range one-particle Hamiltonian $h(t/T)$ with a piecewise continuous 1-periodic shape and $\sup\|h\|\le1/2$. No spatial periodicity or common eigenbasis is needed. Use a lattice with polynomial ball growth. The many-body Hamiltonian is the number-conserving second quantization. For each site use an independent copy of $L^2([-4,4],p(E)\,dE)$ with energy multiplication $B$ and contact vector $1$. The probability density $p$ is that of the sum of four independent uniform variables on $[-1,1]$,

$$
p(E)=\frac{(4-|E|)_+^3-4(2-|E|)_+^3}{96},\qquad
k(t)=\int e^{-itE}p(E)\,dE=(\sin t/t)^4 .
$$

Let $J$ map each sample coordinate to its contact vector, so $J^*J=I$. Write $P$ for sample projection and $V$ for the off-diagonal operator with lower-left block $J$ and upper-right block $J^*$. The joint one-body Hamiltonian is $h(t/T)\oplus B+gV$. The reservoir is the gauge-invariant quasi-free state at inverse temperature $\beta>0$, chemical potential zero and covariance $f(B)$, $f(x)=(1+e^{\beta x})^{-1}$. Start in a product with any even sample state. Suppose

$$
0<T\le 1/100,\qquad 0<g\le1/4,\qquad \mu=g^2.
$$

Let $F$ be the isolated one-body principal Floquet Hamiltonian at the initial phase, $F_N$ its expansion through $T^N$, $D=F\oplus B$ and $K_g=(i/T)\log U_g(T,0)$ for the **joint** one-body propagator. Define

$$
L=\beta/4,\qquad H=\frac{7\zeta(3)\beta^2}{2\pi^3},\qquad
b_N=-\log(2-e^{1/2})\,\frac{T^{N+1}}{1-T}.
$$

**Claim.** The sample approaches a periodic quasi-free state with stroboscopic covariance $Q_\infty=P f(K_g)P$ restricted to the sample. With $Q_{\rm st}=P f(D+gV)P$,

$$
\begin{aligned}
\|Q_\infty-Q_{\rm st}\| &\le g^2 T^2(9 L+64 H),\\
\|Q_{\rm st}-f(F)\| &\le g^2 H/2,\\
\|Q_\infty-f(F_N)\| &\le g^2[H/2+T^2(9 L+64 H)]+L b_N .
\end{aligned}\tag{1}
$$

At fixed contact strength, increasing frequency need not remove the equilibrium contact correction. The first line compares two systems with that correction included and with the same isolated $F$. In particular it is **not** a claim of quadratic accuracy relative to the time average of $h$.

For an observable $A$ on $m\ge1$ sites, write $C_m=4^m(2m)!\,4m$ and $K_f=\int_0^\infty|\int p(E)f(E)e^{-iuE}\,dE|\,du$. In the periodic frame, a conservative error bound at $t=nT$ relative to the Gibbs state of $H_*=\mathrm d\Gamma(F_N)$ is

$$
C_m\|A\|\left[
\frac{3+12(4/3+K_f)}{1+g^2t}
+g^2\big(H/2+T^2(9L+64H)\big)+L b_N\right].
\tag{2}
$$

Thus a sufficient relaxation time for the first term to cost at most $\epsilon\|A\|$ is $C_m[3+12(4/3+K_f)]/(g^2\epsilon)$, rounded up to a strobe. The bath constant is finite, for example $K_f\le1+\|(pf)''\|_1$ by two integrations by parts. The bath is taken continuous from the start. There is no uniform late-time assertion for finite bath discretizations.

## 2. Isolated frame

For complex $z$ form the one-cycle map $S(z)$ generated on $[0,1]$ by $zh(s)$. On $|z|\le1$, $\|S(z)-I\|\le e^{|z|/2}-1<1$. Hence $F(z)=i\log S(z)/z$ is analytic with a removable zero-parameter singularity. Its norm on the unit circle is bounded by $-\log(2-e^{1/2})$. Cauchy estimates give $\|F(T)-F_N\|\le b_N$. For real $T$, unitarity gives $\|S(T)-I\|\le T/2$ and $\|F\|\le(1/2)/(1-T/2)<1$. Each order $n$ contains products of at most $n+1$ finite-range matrices. Their summed coefficient has the uniform operator-norm bound just derived, and thus the same entrywise bound. Polynomial ball growth gives exponential spatial tails. The many-body commutator expansion agrees order by order because $\mathrm d\Gamma$ preserves commutators. For example one can truncate at $N=\lfloor1/(2T)\rfloor$. Equation (1) works at any prescribed order. There is no finite optimal-divergence order in this class.

With $S(t,0)$ now denoting the physical isolated evolution, put $M(t)=S(t,0)e^{itF}$. Then $M$ is periodic, $M(nT)=I$, $\sup_t\|M(t)-I\|\le\delta=3T/2$. Transform by $M(t)\oplus I$. The generator becomes $D+gV(t)$, with lower-left block of $V(t)$ equal to $J M(t)$. Denote this propagator by $U(t,s)$. Its one-period map starting at zero agrees with the laboratory map.

## 3. Decay without a Markov approximation

For starting phase $s$ set $G_s(u)=P U(s+u,s)P$ and $Y_s(u)=e^{iuF}G_s(u)$ for $u\ge0$, extended by zero for $u<0$. Write $w(u)=\sup_s\|Y_s(u)\|$ and $a(u)=\sup_s\|Y_s'(u)\|$ on the positive half-line (essential bounds suffice). Eliminating the bath in the Schrödinger equation gives, for $u>0$,

$$
Y_s'(u)=-\mu\int_0^u k(v)e^{iuF} M(s+u)^*M(s+u-v)
                      e^{-i(u-v)F}Y_s(u-v)\,dv .
\tag{3}
$$

In particular $a\le\mu |k|*w$. Define $D_0=\int_0^\infty k(v)e^{ivF}\,dv$. Fourier inversion and the explicit density give

$$
\operatorname{Re}D_0=\pi p(F)\ \ge (23\pi/96)I\ \ge d I,\qquad d=3/4 .
$$

Write (3) as $Y_s'=-\mu D_0Y_s+\mu R_s$, with $Y_s(0)=I$. The remainder is bounded by

$$
r(u)=2\delta (|k|*w)(u)+
\int_0^\infty |k(v)|\sup_s\|Y_s(u)-Y_s(u-v)\|\,dv.
$$

We give details of the uniform estimates. First take all norms on $0\le u\le b$ with arbitrary finite $b$. Write $\|z\|_W=\int_0^b(1+\mu u)|z(u)|\,du$, $X=\|w\|_W$, $Z=\|r\|_W$ and use the full half-line for scalar kernel integrals. The weight is submultiplicative. From $|k(v)|\le\min(1,v^{-4})$,

$$
\int (1+\mu v)|k(v)|\,dv\le K=4/3+\mu,\quad
\int v(1+\mu v)|k(v)|\,dv\le M_1=1+4\mu/3 .
$$

For a fixed lag $v$ the norm of the increment envelope is at most $v(1+\mu v)(1+\|a\|_W)$. This follows by integrating $a$ over the preceding interval of length $v$ with one unit atom at zero for the jump. This step takes the supremum over phases **inside** the estimate. It gives

$$
Z\le M_1+c X,\quad c=K(\mu M_1+2\delta),\qquad
X\le E_1/\mu+E_1 Z,\quad E_1=1/d+1/d^2 .
$$

The last inequality uses variation of constants with $e^{-\mu d u}$. At the upper endpoints of the allowed box $E_1 c=219961/518400<0.43$ and $\mu X\le E_1(1+\mu M_1)/(1-E_1 c)\le42000/7279<6$. Also $\mu Z<0.86$. Since $(1+x)e^{-dx}\le1/d$, variation of constants pointwise yields, now with $b\to\infty$,

$$
\int_0^\infty(1+\mu u)w(u)\,du \le 6/\mu,\qquad
w(u)\le3/(1+\mu u).
\tag{4}
$$

These statements hold for the exact sample return for every starting phase. Only scalar kernel bounds and one-particle norms entered.

## 4. Identification and rate

First initialize the sample in the quasi-free state with covariance $f(F)$ so the full covariance is $Q_0=f(D)$. The time-dependent covariance is $U(t,0)Q_0 U(t,0)^*$. Differentiating $U(t,u)Q_0U(t,u)^*$ in $u$ gives the compression of the difference from $Q_0$ as

$$
-ig\int_0^t P U(t,u)[V(u),Q_0]U(t,u)^*P\,du .
\tag{5}
$$

For a reservoir injection at time $u$, Duhamel's formula relative to $D$ gives

$$
P U(t,u)\big|_{\rm bath}
=-ig\int_u^t P U(t,s)P M(s)^* J^*e^{-iB(s-u)}\,ds.
$$

Applied to $J$ or $f(B)J$ this has norm bounded by $g(4/3)$ or $g K_f$, respectively, by $\|G\|\le1$. Thus the compressed integrand in (5), including its prefactor, is at most $2\mu w(t-u)(4/3+K_f)$. At fixed phase the expression in the age $t-u$ is independent of the number of elapsed periods. Extending its upper integration limit to infinity gives a periodic limit with tail at most $12(4/3+K_f)/(1+\mu t)$ by (4).

To identify it, $\|U(T,0)-I\|\le(4+g)T<1/2$ permits the norm-convergent logarithm for the joint system. The decoupled joint logarithm gives $K_0=D$ without spectral folding. At every fixed finite sample volume the contact is finite rank. Duhamel, the logarithm series and continuous functional calculus imply $f(K_g)-Q_0$ is compact. Moreover $P U(t,0)v\to0$ for every fixed vector $v$. For the sample this follows from (4). For a bath vector, $J^*e^{-iBs}v\to0$ by the Riemann–Lebesgue lemma in each of the finitely many channels. The preceding injection formula and the integrable envelope in (4) give the limit by convolution. Consequently $U(t,0)^*$ sends each fixed sample vector weakly to zero. The compression of the evolved compact difference tends to zero in norm. Evolving $f(K_g)$ gives a periodic orbit since it commutes with $U(T,0)$. This proves the asserted identification. Compactness is used only for identification at each volume. The rate comes from (5).

For any even initial sample state, expand a local observable in products of Majoranas on its $m$ sites. There are at most $4^m$ monomials with coefficients bounded by $\|A\|$ by normalized trace orthogonality. Each evolved Majorana on a unit sample vector can be replaced by its bath part at cost at most $w(t)$ in norm, with both fields of norm at most one. The bath-only expectation is the same for both preparations. For a product of length $j\le2m$ the difference is bounded by $2j w(t)$. For two gauge-invariant quasi-free states with sample covariance difference $\epsilon$ in norm, a Majorana pair changes by at most $2\epsilon$. Wick pairing and telescoping each product give a bound of $j!\,j\epsilon$ for even $j\ge2$ (odd expectations vanish). Such estimates also hold in the laboratory at fixed phase by unitary rotation of the sample fields. These bounds, with (1), imply (2) and attraction on all local observables. Uniqueness refers to this reservoir preparation and arbitrary even sample preparations.
## 5. Why the contact-dependent drive error is quadratic in the period

Use the bath's channel symmetry. Write $\bar M=T^{-1}\int_0^T M(t)\,dt$ and take the unitary polar factor $W$ of $\bar M$, which is invertible since $\delta<1$. The matrix variance identity gives

$$
0\le I-\bar M^*\bar M=
\overline{(M-\bar M)^*(M-\bar M)}
\le\overline{(M-I)^*(M-I)}\le\delta^2 I .
$$

Hence $\|\bar M-W\|\le\delta^2$. Write $\bar V$ for the mean coupling and $V_W$ for the coupling with lower-left block $JW$. A constant rotation by $W$ on every bath energy fiber is unitary, commutes with $B$ and leaves the sample fixed. Thus $P f(D+gV_W)P=Q_{\rm st}$. This absorbs a possibly first-order coherent rotation of the contact.

Here are explicit derivative bounds for time ordering. Use a real variable $y$ with $|y|\le1/4$. Put $X_y=U_y(T,0)$ in the periodic frame, $Z_y=e^{-iT(D+y\bar V)}$, $b=17/4$, $x=bT\le17/400$. For $j=0,1,2$ let $\Delta_j=\|\partial_y^j(X_y-Z_y)\|$. The zeroth and first Dyson orders cancel. At order $n\ge2$ there are $(n)_j=n!/(n-j)!$ derivative placements. A differentiated factor is bounded by one, any other by $b$. The change in any factor is bounded by $2\delta$ if differentiated and $2|y|\delta$ otherwise. Telescoping across the $n$ factors and integrating the ordered simplex gives

$$
\begin{aligned}
\Delta_0&\le 2\delta |y| x(e^x-1)\le16T^3,\\
\Delta_1&\le 2\delta T[(1+x)e^x-1]\le30T^3,\\
\Delta_2&\le 2\delta T^2(2+x)e^x\le7T^3 .
\end{aligned}
$$

The last two lines use $2\delta\, n(n)_j b^{n-j}T^n/n!$ as a termwise majorant. The rounded constants follow from $e^x\le(1-x)^{-1}$.

Both period maps are within $1/2$ of $I$, and their first two real derivatives have norms at most $T,T^2$ by unitary Duhamel insertions. The first three Fréchet derivatives of $\log$ on this ball have norms at most $2,4,16$ by differentiating its power series. The logarithm of $Z_y$ is linear in $y$ up to its constant term. The twice differentiated chain rule and the mean-value bounds along the chord therefore give

$$
\|K_y''\|\le(2\Delta_2+8T\Delta_1+20T^2\Delta_0)/T\le17T^2 .
$$

At $y=0$ the two maps coincide. With $L_0=K'_0$, the once differentiated estimate gives $\|L_0-\bar V\|\le60T^2$, so $\|L_0-V_W\|\le63T^2$ and $\|L_0\|\le1+63T^2$. Conjugation by $I\oplus(-I)$ sends $y$ to $-y$, hence $L_0$ is off diagonal. Taylor's formula gives

$$
\|K_g-D-gL_0\|\le9g^2 T^2.
\tag{6}
$$

For completeness, $f$ has operator derivative bounds $\|Df\|\le L,\ \|D^2 f\|\le H$ on bounded self-adjoint arguments, uniformly in dimension. The partial fractions of the hyperbolic tangent, obtained by logarithmically differentiating the product for $\cosh(\beta z/2)$, give

$$
 f(A)=\tfrac12 I-\frac1\beta\sum_{n\ge0}
 [(A-i\nu_n)^{-1}+(A+i\nu_n)^{-1}],\quad
 \nu_n=(2n+1)\pi/\beta .
$$

The paired series converges on every bounded set. Resolvent differentiation gives $2\sum\nu_n^{-2}/\beta=L$ and $4\sum\nu_n^{-3}/\beta=H$. For any off-diagonal $Y$, $P Df(D)[Y]P=0$ by the block structure. Consequently along the segment from $gV_W$ to $gL_0$ the derivative after sample compression can be estimated by subtracting $Df(D)$. The difference of the compressed Fermi functions is bounded by $H g^2(1+63T^2)63T^2\le64 H g^2 T^2$. Combining with (6) proves the first line of (1). The same zero-linear-term observation with $gV$ gives the second line by Taylor's integral remainder. The isolated truncation contributes at most $Lb_N$.

One can identify the leading static correction explicitly. For a sample eigenvalue $a$ of $F$, rotate the reservoir channels by the same basis change. The scalar sample entry of $Q_{\rm st}$ is

$$
f(a)+g^2\int p(E)
 \frac{f(E)-f(a)-f'(a)(E-a)}{(E-a)^2}\,dE+\mathcal R,\qquad
|\mathcal R|\le\frac{2g^4}{\beta}\sum_{n\ge0}\nu_n^{-5}.
$$

At $E=a$ use $f''(a)/2$. To see the coefficient, the quadratic resolvent term at spectral parameter $z$ is $(a-z)^{-2}\int p(E)/(E-z)\,dE$, the displayed divided difference for the resolvent function. Odd compressed derivatives vanish by the same sign symmetry. The fourth derivative bound follows from $4!$ resolvent insertion orders. This expansion concerns the static reference, with the separate error in (1) for the driven system.

## 6. Detailed balance and scope of the effective description

The bath is thermal at the same temperature in every channel, number conserving, with spectral weights $p(E) f(E)$ for occupied modes and $p(E)[1-f(E)]$ for holes. In a weak-contact, frequency-resolved description relative to $F$, transitions adding or removing a single fermion have sideband energies $a+2\pi n/T$. For $|a|\le1$ all $n\ne0$ lie outside the band. At a degenerate eigenspace with projection $P_a$, the two Golden Rule rate forms in the same one-particle basis have the common positive factor

$$
2\pi g^2 p(a)\,P_a\bar M^*\bar M P_a.
$$

It is bounded below on the eigenspace by $2\pi g^2 p(a)(1-\delta^2)$. The occupied-to-hole scalar ratio is $f(a)/(1-f(a))=e^{-\beta a}$. Diagonalizing that common form within a degenerate eigenspace gives ordinary detailed balance for each effective mode. This identifies what the rate description would predict. Neither a secular approximation uniform in the many-body spacings nor exact Markov dynamics is used in (1)–(5). Resolving degeneracies by an arbitrary secular approximation is unnecessary here.

Removing contact channels may leave a decoupled eigenmode with a conserved occupation. A bath extending to resonant sidebands need not have the central rate ratio after summing harmonics. Both assumptions have physical content. One can conjugate the entire sample model by a fixed finite-depth parity-preserving local circuit, conjugating the contacts, observables and effective Gibbs state with it. The proof survives with an enlarged local support. This is still a reducible family.

## 7. Comparisons and checks

The isolated prethermal expansion and its lifetime in more general models are studied by [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797). See also the [dipolar-spin observations](https://arxiv.org/abs/1912.05799). [Shirai, Mori and Miyashita](https://arxiv.org/abs/1410.0464), [Shirai et al.](https://arxiv.org/abs/1511.06864) and [Mori's review](https://arxiv.org/abs/2203.16358) discuss conditions for Floquet–Gibbs behavior, including suppressing drive sidebands. [Iadecola and Chamon](https://arxiv.org/abs/1412.5599) study the role of particle reservoirs. The featureless bath in the model of [Matsyshyn et al.](https://arxiv.org/abs/2301.00811) can produce a staircase occupation in the weak-contact limit, illustrating why the bandwidth matters. [Raman et al.](https://arxiv.org/abs/2607.16391) address dissipative stabilization of many-body order. This submission focuses on a quantitative finite-contact theorem for the specified continuum bath, including a volume-uniform decay estimate and the second-order contact rotation cancellation. It does not claim that cooling by a band-limited reservoir is new.

The accompanying tests check the constants with rational arithmetic and compare a two-site drive using two noncommuting one-body matrices with finite quadrature models. They also test loss of relaxation when one isolated mode is left dark. Finite quadrature tests cover the indicated times only. The continuum limit, long-time claim and volume uniformity come from the estimates above.
