# What one compact test can miss in the trace channel

Part I of the partial result for [YM-E2](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E2/). Work in a single four-dimensional vacuum sector, after forming the continuum and infinite-volume theory. The question is an implication between the two tests in the block. No exponential estimate on the actual Yang–Mills solution is assumed to have been established.

## 1. Precise input and conclusion

Let $\Theta$ be a centered Hermitian scalar with positive Källén–Lehmann measure $\rho(ds)$, $s$ the **squared** mass. Assume the forward spectral condition and the usual reflected two-point representation below, with no residual four-momentum-zero contribution. Assume $\rho$ is nonzero. The first assertion only uses these scalar hypotheses. The second uses, in addition, that $\Theta$ is the centered metric trace of a covariant, conserved, symmetric tensor field in a positive-metric vacuum theory.

For a real, nonzero $f\in C_c^\infty((0,\infty)\times\mathbb R^3)$ define
$$
 A_f(z,k)=\int f(\tau,x)e^{-z\tau+i k\cdot x}\,d\tau\,d^3x,\qquad
 \omega_s(k)=\sqrt{|k|^2+s}.
$$
Use the positive-time vector with the vacuum projection removed and the reflected adjoint, so
$$
 G_f(t)=\langle\psi_f,e^{-tH}\psi_f\rangle
  =\int_{[0,\infty)}\!\rho(ds)
    \int_{\mathbb R^3} e^{-t\omega_s(k)}
         |A_f(\omega_s(k),k)|^2\,\frac{d^3k}{2\omega_s(k)}.                 \tag{1}
$$
Absorb harmless Fourier constants in $\rho$. The measure giving this Laplace transform is finite by positive-time separation and temperedness. At $s=0$ the single point $k=0$ has zero shell measure. No contact terms enter (1). Set
$$
 B_f=\{s\ge0:A_f(\omega_s(k),k)=0\ \text{for all real } k\}.
$$

**Proposition 1.** For any finite $d>0$, $B_f\cap[0,d^2]$ is finite, and
$$
 G_f(t_j)\le \exp(-dt_j+o(t_j))\quad(t_j\to\infty)
 \quad\Longleftrightarrow\quad
 \rho\big([0,d^2)\setminus B_f\big)=0.                              \tag{2}
$$
For the reverse implication the estimate holds for all $t\ge0$ with constant $G_f(0)$. In particular the only possible spectral measure below $d$ consists of finitely many atoms invisible to the test. Neither discreteness nor a density is posited for $\rho$.

**Proposition 2.** For a genuine conserved stress trace the zero-mass atom is absent. Thus, under the stated hypotheses, existence of **one** real compact smearing with nonzero centered vector and some strictly positive exponential rate is equivalent to a **common** strictly positive threshold for the whole trace field. The common threshold need not be the observed rate. An explicit valid choice is
$$
 d_f=\min\big(\{d\}\cup\{\sqrt{s}:s\in B_f,\ 0<s< d^2\}\big)>0.        \tag{3}
$$
This proves an equivalence of positive-threshold questions for such a trace. It gives no hypothesis-free positive $d$. A generic scalar label can have a massless atom, so naming a scalar a trace cannot replace the tensor hypothesis.

## 2. Proof of Proposition 1

A positive energy law with positive weight in $[0,d)$ has positive weight in $[0,c]$ for some $c<d$. Its Laplace transform then dominates a positive constant times $e^{-ct}$, contradicting even the subsequence estimate. Conversely absence below $d$ gives the asserted upper estimate. At each fixed $0\le s<d^2$, the momenta with $\omega_s(k)<d$ form an open ball. The integrand weight there vanishes almost everywhere exactly when the continuous transform vanishes there. The restriction is real analytic on $\mathbb R^3$ for $s>0$ and on the connected punctured space for $s=0$. It must vanish on the entire shell by uniqueness. This proves (2) by positivity and Tonelli. Equivalently test a countable dense subset of momenta for measurability.

There exists a fixed **nonzero** $k_0$ such that $A_f(z,k_0)$ is not identically zero in $z$. Otherwise Fourier uniqueness on imaginary $z$ and continuity at $k=0$ force $f=0$. Each invisible shell gives a distinct zero $z=\sqrt{|k_0|^2+s}$ of this entire function. Those zeros in a compact interval are finite, including at its endpoints. This is the step excluding infinitely many invisible masses accumulating at zero.

## 3. Why a stress trace cannot hide a massless atom

The matrix measure of a symmetric covariant conserved tensor with positive metric is transverse. On the punctured future light cone its range is along $p\otimes p$, hence has vanishing metric trace. This fact is already in [Hollenbeck, Lemma 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [Rubtsov, §2](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218). Here is a direct check to distinguish this orbit from a vacuum atom.

Restrict the locally finite matrix measure to this orbit. By transitivity it has a smooth equivariant density relative to the invariant shell measure. Indeed average its covariant transforms against a smooth compactly supported function of unit integral on the Lorentz group. Covariance leaves the measure unchanged, and the orbit map is a submersion. In local coordinates integration along the stabilizer gives a smooth kernel, with compact source range for any compact target set. This removes any choice of pointwise measurable representative. At a fixed null $p$ the density $M$ is positive and invariant by congruence under the little group. Conservation puts its range in $\operatorname{Sym}^2(p^\perp)$ after raising indices. Little-group null rotations act unipotently there. They act unitarily on the range for the metric obtained by transporting the Euclidean metric through a full-column factor of $M=BB^*$. In fact $LB=B U$ for a unitary $U$ by $LML^*=M$. Thus each such rotation acts trivially on the range. In a basis $p,e_1,e_2$ of $p^\perp$ the shifts $e_i\mapsto e_i+a_i p$ fix only multiples of $p\otimes p$ among symmetric tensors. This proves the claim. At the origin uniqueness of the translation-invariant line and centering remove the atom. The two exclusions have different reasons.

Equations (2) and (3) now give $\rho([0,d_f^2))=0$, which implies the common threshold in (1), including for sign-changing tests. Conversely a nonzero nonnegative smooth bump gives a nonzero vector by continuity of the transform near zero spatial momentum and nonzero $\rho$. This proves Proposition 2. The same argument applies under the scalar hypotheses alone whenever the absence of a massless atom is known independently.

## 4. A test-only bound and an exact division test

Each blind shell forces zeros of **both signs**. To see this without a multivariable division theorem, put $h=-( -\Delta_E+s)^{-1}f$ on $\mathbb R^4$, using the decaying fundamental solution, including at $s=0$. Then $(\Delta_E-s)h=f$. Below the time support of $f$ its spatial transform is
$$
 \widehat h(\tau,k)=-e^{\omega_s(k)\tau} A_f(\omega_s(k),k)/(2\omega_s(k)).
$$
The singularity at $k=0$ in the massless formula is locally integrable. The decaying kernel is the inverse transform of this multiplier, with no distribution supported at $k=0$. If $s\in B_f$, $h$ vanishes in that lower half-space. Elliptic regularity gives smoothness, and analytic continuation off $\operatorname{supp} f$ gives zero in the unbounded component of its complement. Consequently its support is contained in the compact convex hull of $\operatorname{supp} f$, still strictly in positive time. Conversely integration by parts shows
$$
 A_f(z,k)=(z^2-|k|^2-s) A_h(z,k).
$$
Thus $s\in B_f$ exactly when the test is divisible by $\Delta_E-s$ within smooth compact positive-time tests. Removing a factor leaves every other distinct blind shell blind. The argument applies successively to any finite list.

In particular choose a real projection $g$ of the spatial transform at fixed momentum (a cosine or sine projection, or the spatial integral), with $g$ not identically zero. If $g$ changes sign at most $r$ times, at most $\lfloor r/2\rfloor$ distinct nonnegative squared masses are blind over the **entire** axis. Indeed $\int g(\tau)e^{-z\tau}d\tau$ has two real zeros per shell counting multiplicity, including the double root at zero when both momentum and mass vanish. It has at most $r$ real zeros counting multiplicities. For a one-sign function this is immediate. At a sign transition $\tau_0$, differentiate $e^{z\tau_0}$ times the transform. The new integrand is $(\tau_0-\tau)g(\tau)$ times the exponential, with one fewer transition. Apply Rolle's theorem with multiplicity to any finite list of zeros and use induction. Zeros between sign intervals permit any separating $\tau_0$. Thus even **one sign change** in a suitable nonzero projection costs no threshold at all.

A separate finite lower certificate for (3) needs no inspection of the actual spectral measure. Choose nonzero $k_0$ for which the massless response $a=|A_f(|k_0|,k_0)|$ is positive, possible whenever $0\notin B_f$. For $L=\int \tau|f|$ the transform is $L$-Lipschitz along the nonnegative real axis. A hidden mass must satisfy
$$
 s\ge (|k_0|+a/L)^2-|k_0|^2.
$$
If the massless shell itself is blind, divide out its factor until it is no longer blind. This terminates because the entire restriction at a suitable fixed $k_0\ne0$ has finite order of vanishing. The set of strictly positive blind masses is unchanged. Use the last test in the certificate. Equivalently one can use its first nonzero Taylor coefficient and a derivative remainder bound.

## 5. Sharp controls

* Two independent free scalar fields with masses $0\le a<b$ give a scalar sum with both mass atoms. Use $f=(\Delta_E-a^2)h$ with $h$ a positive bump. The measured rate is $b$ and the common threshold is $a$. Setting $a=0$ refutes the assertion for a scalar with an uncontrolled massless atom. All vectors here are centered. They do not belong to the zero-energy subspace.
* For $a>0$ one can also hide a pole of a **conserved stress trace**. Take a massive free scalar of mass $a$, with its Wick-ordered canonical stress tensor and add $c(\partial_\mu\partial_\nu-g_{\mu\nu}\Box)\phi$, $c\ne0$. This is conserved identically. The trace acquires $3ca^2\phi$ by the field equation and has a one-particle pole. The canonical trace $-:(\partial\phi)^2:+2a^2:\phi^2:$ creates two particles with threshold $2a$ and nonzero amplitude near rest (the pair coefficient is proportional to $p\cdot q+2a^2$). The same $f$ kills the pole and leaves the two-particle edge. This illustrates actual rate loss. The added stress term contributes no compact Ward flux, by integration against the gradient of a cutoff and commutation of derivatives. The example tests the stated field-theoretic hypotheses, without claiming this modification is allowed in the Yang–Mills label register. Compare the different use of a free-field improvement in [Rubtsov §10](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218).
* The sign-count cutoff at two changes is attainable. Take $h=\eta(\tau-2)\varphi(x)$, $\eta(u)=\exp[-1/(1-u^2)]$ inside $(-1,1)$ and zero outside, with $\varphi$ a positive bump. The time marginal of $f$ is proportional to $\eta''-a^2\eta$. Its interior sign equals that of $6u^4-2-a^2(1-u^2)^4$, strictly increasing in $u^2$ from a negative value to a positive value. There are exactly two changes.
* A trace threshold alone cannot force a gap in the whole Hilbert space under these general axioms. Tensor the massive example with a free massless Maxwell sector carrying a traceless stress tensor in flat space. The trace sees the massive sector only. The other sector has no gap.

No uniqueness of the physical phase, physical pole assignment or positivity of a Yang–Mills rate is inferred.

## 6. Exact possible sets of invisible masses

For a nonzero compact test let $D=\{\sqrt s:s\in B_f\}$. The exact conditions on $D\subset[0,\infty)$ are local finiteness and
$$
 \sum_{m\in D,\ m>0}1/m<\infty.
$$
Every such set occurs for a real smooth test in **any** prescribed nonempty open positive-time region, regardless of the spectrum. Thus the local statement in §2 is part of a global restriction. The following proof gives the construction.

**Necessity.** Fix the nontrivial entire restriction from §2. It is bounded on the right half-plane because the time support is positive. Choose $b>0$ where its value is nonzero. Map that half-plane to the disk by $w=(z-b)/(z+b)$. For any finite subset of the transformed zeros $w_j$, division by the corresponding disk factors $(w-w_j)/(1-\overline{w_j}w)$ does not increase the supremum norm. Indeed apply the maximum principle on concentric disks and take their radii to one. Hence the product of the $|w_j|$ is bounded below by the ratio of the value in modulus at the center to the original supremum. This forces summability of $1-|w_j|$ and therefore of $1/m$ at infinity for $z=\sqrt{|k_0|^2+m^2}$. Local finiteness covers the rest.

**Sufficiency.** Take a nonnegative nonzero bump inside a small box whose closure lies in the given region. Choose a finite head of the positive masses so large that the box enlarged by $8\sum_{\rm tail}1/m$ on each side is still inside the region. Convolve the bump, for each tail mass, in each of the four coordinates with eight normalized interval measures on $[-1/m,1/m]$. Apply the operators $1-\Delta_E/m^2$ for all positive masses, head included, and one additional $\Delta_E$ if $0\in D$. Define this using finite truncations, pairing each tail mass with its convolutions.

On real Euclidean Fourier variables $\xi$ each tail multiplier has modulus at most one. Indeed
$$
 (1+|\xi|^2/m^2)\prod_{j=0}^3|\operatorname{sinc}(\xi_j/m)|^8
 \le \prod_{j=0}^3(1+\xi_j^2/m^2)|\operatorname{sinc}(\xi_j/m)|^8\le 1 .
$$
Here $\operatorname{sinc}(u)=\sin(u)/u$ with value one at zero. For $|u|\le 2$, the alternating series gives $0<\operatorname{sinc}(u)\le 1-2u^2/15$. For larger arguments use $1/|u|$. At fixed $\xi$ each tail multiplier is $1+O_\xi(m^{-2})$. The bump transform times the fixed head polynomial dominates with every derivative weight. The inverse transforms converge uniformly with all derivatives and have common compact support by construction.

On every prescribed shell a factor vanishes in all sufficiently long truncations. At any other $s\ge0$ evaluate at $k=0$, $z=\sqrt s$. The bump factor is strictly positive, every tail convolution contributes $(\sinh(z/m)/(z/m))^8$ with continuous extension, and every positive mass operator contributes $1-s/m^2$. The additional Laplacian if present contributes $s$. The tail product has no zero here since the deviations from one are summable. Compact support makes these evaluations continuous under the above limit. This proves exact realization and nontriviality.

For instance masses $2^n$, $n\ge1$, can all be hidden, while masses $n$, $n\ge1$, cannot all be hidden. The construction is a result about the **test**, with no assignment of physical Yang–Mills poles.
