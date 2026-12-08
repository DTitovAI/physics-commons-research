# A positive bandwise total-scattering floor from a coupled inventory

## 1. Statement and scope

Consider [PC-3618](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3618), with time dependence $e^{-ikt}$ and vacuum wave speed and impedance one. All material, including any prescribed inclusion, lies in $D\subset B_R(0)$ of volume at most $V$, with $R,V>0$. The set $D$ may change with the layout. Write $d$ for the incident unit direction, $e$ for the possibly complex unit transverse electric polarization and $u=(e,d\times e)$ for the constant six-vector of norm $\sqrt 2$. The incident field is $e^{ikd\cdot x}u$.

Take a local constitutive matrix $I+C(z,x)$ in electric and magnetic coordinates, with $C=0$ outside $D$. Assume the multiplication operator $C(z)$ is analytic and bounded at each $z$ in the upper half-plane, and $\operatorname{Im}(zC(z))\succeq0$. This is passivity of the susceptibility relative to vacuum. At one chosen $\xi>0$ require the following uniform inventory data for the allowed arrangements:

$$
0\preceq C(i\xi,x)\preceq M I,\qquad
\int_D u^\dagger C(i\xi,x)u\,dx\ \ge J>0 .
$$

In particular a scalar dielectric inventory with fixed volumes $V_j$ has $C=\operatorname{diag}(\chi I_3,0)$ and one can use $M=\max_j\chi_j(i\xi)$ and $J=\sum_j V_j\chi_j(i\xi)$ when these satisfy the hypotheses. A fixed inclusion may itself provide the entire lower bound on $J$. No real-frequency loss floor, boundary smoothness, feature size, or uniform real-axis field estimate is assumed. We use the outgoing far pattern obtained by limiting absorption, as justified in Section 3, at almost every real frequency.

For $0<a<b$ define

$$
d\nu(k)=\frac{\xi\,dk}{\pi(k^2+\xi^2)},\quad
m=\nu([a,b])=\frac{\arctan(b/\xi)-\arctan(a/\xi)}{\pi},\quad
A=\frac{\xi J}{(1+M e^{2\xi R})^2},\quad H=2\xi MV .
$$

Choose any integer $N\ge\max(2,8bR)$ large enough that

$$
2048 H (N+1)\frac{(2bR)^{N-1}}{(N-1)!}\ \le\ m^2 A . \tag{1}
$$

**Theorem.** For each layout, on a subset of $[a,b]$ of $\nu$-measure at least $(1-2/\pi)m$, the total scattering cross section satisfies

$$
\sigma_{\rm sca}(k)\ \ge\
\frac{a^2 m^2 A^2}{256\pi (N+1)^2}. \tag{2}
$$

This bounds the infimum over all layouts of the in-band essential supremum, and hence also the usual worst-case value. Divide (2) by a specified positive reference area for the normalized form. The good frequencies can depend on the layout. The estimate concerns **scattering itself**, including in the presence of absorption. It uses no inequality lower-bounding scattering by extinction.

This partial result excludes singular constitutive laws at the imaginary test frequency and does not follow from merely specifying a nonzero material volume. For example a rank-one electric susceptibility along $d$ annihilates this incident field, and the undisturbed vacuum wave solves the full system. That layout has $J=0$ and zero scattering. This also shows why some information about coupling matters.

## 2. A passive response after removal of the incident phase

Use the inner product linear in its second slot, with volume measure. Write $W$ for the self-adjoint free Maxwell operator on the whole space, defined by the Hermitian Fourier multiplier

$$
W(q)=\begin{pmatrix}0&-q\times\\ q\times&0\end{pmatrix},
\qquad W(d)u=u,\quad \|W(d)\|=1 .
$$

With $P$ restriction to $D$ and $P^*$ extension by zero, put
$R_0(z)=P(W-z)^{-1}P^*$, $U_z f=e^{izd\cdot x}f$ on $D$, and
$R_d(z)=U_z^{-1} R_0(z)U_z$. We need the sign of the imaginary part after this nonunitary conjugation.

**Phase lemma.** $\operatorname{Im}R_d(z)\succeq0$ for $\operatorname{Im}z>0$. First replace $U_z$ by $U_{sz}$, $0\le s<1$. The conjugated resolvent on the bounded region is the compression of the full-space multiplier

$$
[W(q)-z(I-sW(d))]^{-1}.
$$

Indeed, conjugating the differential operator adds $szW(d)$. To justify the transformation at infinity, first take smooth input supported in a ball containing $D$. Outside the ball the free outgoing field is a combination of derivatives up to order two of the convolution with $e^{iz|x|}/(4\pi |x|)$. This follows from

$$
(W(q)-z)^{-1}=
\frac{W(q)+zI-\operatorname{diag}(qq^T,qq^T)/z}{|q|^2-z^2}.
$$

After multiplication by $e^{-iszd\cdot x}$ it is square integrable since $s<1$. The shifted equation has a unique square-integrable solution by the multiplier formula, as $I-sW(d)\succeq(1-s)I$. Approximate by smooth inputs in the ball, then compress to $D$. The inverse multiplier has positive imaginary part by $\operatorname{Im}L^{-1}=-L^{-*}(\operatorname{Im}L)L^{-1}$. Finally the compressed conjugations converge in operator norm as $s\uparrow1$, since the region is bounded. This proves the sign. Directly,
$\|R_d(i\xi)\|\le e^{2\xi R}/\xi$.

Let $B=zC$ and define
$T=B(I-R_d B)^{-1}$.
To see invertibility, the operator $W-z-P^*BP$ on the free domain and its adjoint are bounded below in norm by $\operatorname{Im}z$ from the imaginary-part inequalities. Its range is closed by closedness and the lower bound, and dense by the adjoint bound. The resolvent identity now gives
$(I-R_0 B)^{-1}=I+P(W-z-P^*BP)^{-1}P^*B$.
Conjugate on $D$, using that $B$ commutes with scalar phase multiplication. This also gives analyticity.

For $p=Tf$, $v=f+R_dp$ one has $p=Bv$ and

$$
\operatorname{Im}\langle f,p\rangle
=\operatorname{Im}\langle v,Bv\rangle+\operatorname{Im}\langle p,R_dp\rangle\ge0 .
$$

Thus every fixed test $q_f(z)=\langle f,T(z)f\rangle$ is a scalar Herglotz function (allowing real constants). At $z=i\xi$, with $C=C(i\xi)$, write

$$
T(i\xi)=i\xi C^{1/2}L^{-1} C^{1/2},\qquad
L=I-i\xi C^{1/2}R_d(i\xi)C^{1/2}.
$$

The factorization follows by multiplication, with no inverse of $C$. We have $\operatorname{Re} L\succeq I$ and $\|L\|\le1+M e^{2\xi R}$. The same real-part bound for its adjoint gives invertibility, $\|L^{-1}\|\le1$, and $\operatorname{Re}L^{-1}=L^{-*}(\operatorname{Re}L)L^{-1}\succeq I/\|L\|^2$. Consequently

$$
\|T(i\xi)\|\le \xi M,\qquad
h(z)=\langle u,T(z)u\rangle,\qquad
\operatorname{Im}h(i\xi)\ge A. \tag{3}
$$
## 3. From the volume operator to the far field

At complex frequency the total interior field, with the incident phase divided out, is $u+R_d T u$. The actual volume source is $U_z T(z)u$. This is the equation $(W-z)\Psi=zC\Psi$ with the incident plane wave and the free outgoing resolvent. In direction $\theta\in S^2$, put $P_\theta=I-\theta\theta^T$. Define

$$
F(\theta,z)=[P_\theta,\ -\theta\times]\int_D e^{-iz(\theta-d)\cdot x}(T(z)u)(x)\,dx .
$$

The electric far amplitude multiplying $e^{iz|x|}/|x|$ is $zF/(4\pi)$, by the free resolvent numerator of Section 2 evaluated at $q=z\theta$ and the outgoing scalar Green function. Thus at the real boundary

$$
\sigma_{\rm sca}(k)=\frac{k^2}{16\pi^2}\int_{S^2}|F(\theta,k)|^2\,d\Omega .
$$

For $f(\theta,z)=e^\dagger F(\theta,z)$ the test vector before the scalar exponential is $u_\theta=(P_\theta e,\theta\times e)$. It has norm at most $\sqrt 2$, depends polynomially on $\theta$ through degree two, and $f(d,z)=h(z)$.

**Boundary detail.** If the volume solution has an ordinary limiting-absorption limit in $L^2(D)$, the formulas pass to the boundary directly. Here is also a justification using only tested far patterns. Scalar Herglotz functions have finite nontangential boundary values almost everywhere. Indeed the disk Cayley transform is bounded analytic and has such limits by Fatou's theorem, and its denominator on transforming back is nonzero almost everywhere by boundary uniqueness. The latter fact for a bounded analytic function nonzero at the center follows by applying Jensen's inequality for the mean of its log modulus and Fatou's lemma to minus the log after scaling to norm at most one. Map the upper half-plane to the disk taking $i\xi$ to its center.

For each multi-index $\alpha$ of degree $j$ and each of the six coordinate vectors $b_l$ use $v=(x/R)^\alpha b_l$. The moments $\langle v,T(z)u\rangle$ are linear combinations, by polarization, of $q_{v+i^s u}$ for $s=0,1,2,3$. All these tests have $|q(i\xi)|\le4H$ by (3). They have simultaneous finite boundary values off one null set. For each such scalar function take the principal square root $w_q=\sqrt{-i q}$, using zero for the identically zero function. Then
$\sqrt{|q|}\le\sqrt 2\operatorname{Re}w_q$.
The sum $\sum_{j,\alpha,l,s}2^{-j}w_q$ is analytic with nonnegative real part. Indeed it converges normally by the estimate at $i\xi$, the $O((j+1)^2)$ test count per degree, and Harnack's inequality for each real part with $|w_q|\le\sqrt 2\operatorname{Re}w_q$. The sum has a finite nontangential limit almost everywhere by the same scalar theorem after multiplying by $i$. Consequently all degree-$j$ moments are bounded by $C_k4^j$ in approach to almost every $k$, in any fixed nontangential cone near that point. The constant may depend on the layout.

Taylor expansion of the exponential now passes to those boundary values uniformly in $\theta$. Indeed the degree-$j$ sum of absolute scalar coefficients is bounded by $(2\sqrt 3 R|z|)^j/j!$ in the normalized monomial basis, before the bounded polarization factor. Thus $F$ has the asserted limit and one may integrate the series over the sphere. Only these boundary moments are needed. Notation involving $T(k)$ below in tested expressions means these scalar limits.

## 4. A frequency estimate for fixed tests

For a scalar Herglotz function $g$ with values in the open upper half-plane use

$$
\Phi_s(w)=\frac{1}{\pi}\arg\frac{w-s}{w+s},\qquad s>0 ,
$$

taking the argument in $(0,\pi)$. This is bounded and harmonic there. The fraction has the argument of $|w|^2-s^2+2is\operatorname{Im}w$. Thus $\Phi_s\ge1/2$ inside the semicircle $|w|\le s$, and $\Phi_s\le1/2$ outside. For $|w|>s$ we have $\Phi_s(w)\le(2/\pi)\arctan(s/|w|)$, and for $|w|<s$ we have $1-\Phi_s(w)\le(2/\pi)\arctan(|w|/s)$. Both follow by maximizing the imaginary term at fixed modulus.

The harmonic mean at $i\xi$ uses the probability measure $\nu$ on the real line. Apply the disk mean-value formula and Fatou's lemma to $\Phi_s\circ g$ or its complement. Use strict inequalities for the exceptional boundary events, so no convention is needed at $\pm s$. By (3), with $s=mA/4$,

$$
\nu\{k:|h(k)|<mA/4\}\le 2\Phi_s(h(i\xi))\le m/\pi . \tag{4}
$$

For any scalar test $q$ with $|q(i\xi)|\le C_0$ and $t>C_0$,

$$
\nu\{k:|q(k)|>t\}\le 2(1-\Phi_t(q(i\xi)))\le 4C_0/(\pi t). \tag{5}
$$

For a real constant the latter estimate holds directly. These estimates require no bound on narrow resonances.

## 5. Turning a forward value into angular power

The reproducing kernel at $d$ for spherical polynomials of degree at most $N$ is

$$
D_N(\theta)=\sum_{\ell=0}^N\frac{2\ell+1}{4\pi}P_\ell(\theta\cdot d),
$$

where $P_\ell$ here denotes the Legendre polynomial. For completeness, the azimuthal average of any such polynomial at fixed $t=\theta\cdot d$ is an ordinary polynomial of degree at most $N$ in $t$. Odd transverse powers vanish and even pairs give powers of $1-t^2$. Its value at $1$ is the original value at $d$. Reproduction now follows from Legendre orthogonality and $P_\ell(1)=1$. In particular $\|D_N\|_2=(N+1)/\sqrt{4\pi}$ and $\|D_N\|_1\le N+1$ by Cauchy-Schwarz.

Write $F_N(k)=\int_{S^2}D_N f(\theta,k)\,d\Omega$. In the Taylor expansion of the phase all powers $0\le j\le N-2$ reproduce their forward values exactly. The constant term gives $h$, while powers $j\ge1$ vanish at $d$. With $n=N-1$ set

$$
v_j(x)=\frac1{N+1}\int_{S^2}D_N(\theta)u_\theta
\left(\frac{(\theta-d)\cdot x}{2R}\right)^j d\Omega .
$$

Each test is independent of frequency and $\|v_j\|\le\sqrt{2V}$. We get

$$
F_N(k)-h(k)=(N+1)\sum_{j\ge n}
\frac{(-2ikR)^j}{j!}\langle v_j,T(k)u\rangle . \tag{6}
$$

The polarization identity, also valid for a non-Hermitian operator, gives

$$
\langle v_j,T u\rangle=\tfrac14\sum_{s=0}^3 i^{-s}q_{v_j+i^s u}.
$$

Each of the four scalar tests has modulus at most $4H$ at $i\xi$. Use (5) with $t_j=(128H/m)2^{j-n}$. The union over all $j\ge n$ of the exceptional events for all four tests has measure at most
$\sum_{j\ge n}64H/(\pi t_j)=m/\pi$.
Outside this union the tested moments in (6) have modulus at most $t_j$. On the band, successive terms in the resulting upper estimate have ratio at most $4bR/N\le1/2$. Hence

$$
|F_N-h|\le\frac{256H(N+1)}{m}\frac{(2bR)^n}{n!}\le mA/8
$$

by (1). Removing also the event in (4) leaves measure at least $(1-2/\pi)m$ in the band with $|F_N|\ge mA/8$. Finally $|F_N|\le\|D_N\|_2\|F\|_2$, which proves (2).

## 6. Size, bandwidth and a check on scale

The degree search in (1) terminates. For $n=N-1\ge 4\exp(1)bR$, the factorial quotient is at most $2^{-n}$ by $n!\ge(n/\exp(1))^n$. For $n\ge6$ one has $n+2\le 2^{n/2}$. Thus one can take $n$ the ceiling of the maximum of $6$, $4\exp(1)bR$, and $2\log_2(2048H/(A m^2))$. The explicit test (1) generally gives a smaller degree. The electrical size enters both by $bR$ and through the choice of imaginary test frequency in $A$. Any admissible $\xi$ may be used, so the lower bounds on the worst case can be optimized over it. At fixed positive center, inventory, $R$ and $\xi$, for small bandwidth $\Delta=b-a$, $m$ is proportional to $\Delta$ to leading order. The explicit degree choice gives a guaranteed floor scaling as $\Delta^2/\log^2(1/\Delta)$ in fixed frequency units. This is a sufficient estimate, with no claim of optimal scaling.

For $R=1$, $[a,b]=[2,4]$, $\xi=2$, $V=4\pi/3$, consider a nondispersive electric susceptibility $3$ of volume $4\pi/3$ with vacuum permeability. Then $M=3$, $J=4\pi$, $m=\arctan(1/3)/\pi>1/10$, $A=8\pi/(1+3\exp(4))^2$ and $H=16\pi$. The [rational check](verify.py) certifies $N=41$ and (2) above $2.34\times10^{-14}$ in squared length units.
To get a class with room to rearrange material, prescribe half that volume inside the same ball and take $D$ to be the occupied portion. Both $J$ and $H$ halve. The same degree works and one quarter of the above floor is guaranteed for **every** arrangement. A second test at $\xi=1/2$ improves this floor, as computed in the script using $m=\arctan(4/33)/\pi$ and $\exp(1)<11/4$. It gives $N=39$ and a floor above $6.16\times10^{-12}$ for the half-volume inventory.

These small numbers should not be used as estimates of the actual minimum. As a normalization check only, take the full solid sphere above at $k=\pi$. In the [Mie convention](https://miepython.readthedocs.io/en/stable/07_algorithm.html) let $\psi(x)=xj_1(x)=\sin(x)/x-\cos(x)$, $\eta(x)=xy_1(x)=-\cos(x)/x-\sin(x)$, $\zeta=\psi+i\eta$. With index $2$ the electric dipole coefficient is

$$
a_1=\frac{2\psi(2x)\psi'(x)-\psi(x)\psi'(2x)}
{2\psi(2x)\zeta'(x)-\zeta(x)\psi'(2x)},\qquad x=\pi .
$$

A conjugate outgoing convention gives the same magnitude. The numerator is $3/(2\pi)$ and the imaginary part of the denominator is $-2+3/(2\pi^2)$. Even this one term contributes $(6/\pi)|a_1|^2>0.11$ in the same units, using the [partial-wave cross section](https://usask-arg.github.io/scatrs/theory/mie.html). It is an example for one layout and frequency only. The purpose of (2) is to give a strictly positive floor uniform over layouts even when losses are allowed.

## 7. Context

The problem is motivated by OQ16 of [Miller and Monticone](https://arxiv.org/abs/2605.24738). Relevant precedents include the [forward sum rule](https://portal.research.lu.se/en/publications/time-domain-approach-to-the-forward-scattering-sum-rule-2/), the [diameter–bandwidth analysis of Hashemi et al.](https://arxiv.org/abs/1203.2190), [Strekha et al. on bandwidth-integrated cloaking](https://arxiv.org/abs/2408.00710), [Cassier and Milton on Herglotz bounds](https://arxiv.org/abs/1610.08592), and [Cassier, Milton and Welters on quasistatic near-field bounds](https://arxiv.org/abs/2601.02169). For the response-operator context see [Welters et al.](https://arxiv.org/abs/1405.0238), [Cassier et al.](https://arxiv.org/abs/1512.05838) and [Zhang et al.](https://arxiv.org/abs/2211.04457).

Our [PC-3615 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/330) addresses an all-frequency trace identity and upper bounds. It does not supply the present in-band lower bound on scattering. The particular steps offered for review are the positivity of the volume response after removing the incident phase and the passage from forward amplitude to angular power using frequency-independent Taylor tests, allowing exceptional frequency sets with a summable measure budget. The argument is for the stated Maxwell susceptibility class. It gives neither an optimal material trade-off nor a general solution for arbitrary passive constitutive laws.
