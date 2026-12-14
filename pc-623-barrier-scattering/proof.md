# A height–radius exclusion for quantum ping-pong, with a strict margin and a fast-drive extension

Denis Titov · Independent researcher · PC-623 · Analytical partial result

## 1. Results

Consider $i\partial_t\psi=(-\Delta+V(t,x))\psi$ in three dimensions. Assume $V$ is real, nonnegative, bounded and supported for all times in one fixed ball of radius $R$. Bounded measurable coefficients suffice (use the unitary Duhamel evolution). This includes the smooth class of [PC-623](https://openrsi.foundation/openrsi-physics/#commons/p/PC-623).

**Theorem 1.** There is a universal $\eta>0$ such that if
$$
R^2\|V\|_\infty\le 2\pi^2+\eta,
$$
every $L^2$ state scatters forward to a free state of the same norm. No condition on temporal frequency, derivatives, recurrence, or spatial monotonicity is required. In particular the mass in each fixed ball tends to zero. The numerical size of the extra margin is not asserted.

**Theorem 2.** In units $R=1$, for any finite peak bound $L$, the same conclusion holds if $0\le V\le L$ and on each successive time block of length $h$ the time average at almost every spatial point is at most $2\pi^2$, with $h$ sufficiently small depending only on $L$. The average may differ on every block. Also, for a fixed smooth compactly supported nonnegative profile $P$ of arbitrary height, every bounded drive with sufficiently small uniform time primitive of $V-P$ scatters, with required smallness depending on $P,L$.

The general existence question posed by Soffer remains open in this work. The number $2\pi^2$ comes from a sharp *auxiliary* radiation-free inequality. It is strictly inside our exclusion region and is not claimed to be a physical transition.

For the blocks in Theorem 2, the quantifiers are: there exists $h_0(L)>0$ such that **any one** $0<h<h_0(L)$ with the stated block property suffices. Scale $x=R x'$, $t=R^2 t'$ and translate the ball to reduce to the unit ball $B$. Inner products below are conjugate linear in the first entry. The order of proof is a support inequality, an outgoing resolvent estimate, a spacetime argument and an averaging argument.

## 2. A sharp support inequality

If $u\in H^2(\mathbb R^3)$ is supported in $\overline B$, then for every real $a$,
$$
\|(-\Delta-a)u\|_2^2\ \ge\ \pi^4\|u\|_2^2. \tag{1}
$$
For nonzero $u$, equality requires $a=5\pi^2/4$ and $u$ proportional to
$$
u_*(x)=\frac{\sin(\pi r/2)+\sin(3\pi r/2)}{r}\,1_{r<1},\qquad r=|x|.
$$
Values at zero are taken by continuity. This function and its first radial derivative vanish at the outer boundary.

**Reduction.** For each direction $\theta$ take the derivative $h_\theta(s)$ in $s$ of the plane integral of $u$ on $x\cdot\theta=s$. It is supported in $[-1,1]$ and has integral zero. Its Fourier transform is $i\rho\widehat u(\rho\theta)$ up to a fixed normalization, by Fubini. Polar coordinates and Plancherel give, with the same constant, the integrals of $\|h_\theta\|_2^2$ and $\|(-\partial_s^2-a)h_\theta\|_2^2$ over the sphere as multiples of the two corresponding spatial norms squared. In particular almost every $h_\theta$ belongs to $H^2(\mathbb R)$ and is clamped (value and first derivative zero at both endpoints). This reasoning works directly in distributions since $u$ is integrable and compactly supported.

We prove the inequality on these intervals, splitting into even and odd parts.

**Even part.** The mean is zero. Expand in $\cos(n\pi s)$, $n\ge1$, with coefficients $c_n$ on $[-1,1]$. The endpoint conditions allow a periodic $H^2$ expansion and imply $\sum(-1)^n c_n=0$. Put $A=a/\pi^2$. It suffices to prove strict positivity for a nonzero sequence of
$$
\sum_{n\ge1} [(n^2-A)^2-1]|c_n|^2.
$$
At most one bracket can be nonpositive. If this happens at $n$, each other bracket at $m$ is at least $d(d-2)$ where $d=|m^2-n^2|$. The sum of their reciprocals is at most
$$
\frac13+\frac1{15}+2\sum_{j\ge2}\frac1{6j^2}\ \le\ \frac{11}{15}<1.
$$
Indeed the two nearest neighbors when present have gaps at least 3 and 5 after sorting, and $d\ge 3j$ at index distance $j\ge2$. For the tail use $\sum_{j\ge2}j^{-2}\le1$. The trace identity and weighted Cauchy–Schwarz bound $|c_n|^2$ by $11/15$ times the positive part of the sum. This proves strictness.

**Odd part.** Minimize $b=\|(-\partial_s^2-a)h\|_2$ jointly over normalized odd clamped $h$ and real $a$. Necessarily $a=\|h'\|_2^2$. The two-sine example above on the interval, after normalization, has $a=5\pi^2/4$ and $b=\pi^2$. The minimum is attained. Indeed integration by parts gives
$$
a=\operatorname{Re}\langle(-\partial_s^2-a)h,\,s h'+h/2\rangle
\le b\sqrt a,
$$
since the squared norm of the second factor is $\|s h'\|^2-1/4$. Hence a minimizing sequence with optimal $a$ is bounded in $H^2$, and compactness in $H^1$ plus weak lower semicontinuity suffices.

At a minimizer $a>\pi^2$ by Dirichlet Poincaré on $(0,1)$ and the extra derivative boundary condition. Also $0<b\le\pi^2$. Variation in $h$ at fixed $a$ gives
$$
(-\partial_s^2-a)^2 h=b^2 h
$$
in the open interval (odd testing suffices by parity). Set $x_\pm=a\pm b>0$, $k_\pm=\sqrt{x_\pm}$. The odd solution is a linear combination of $\sin(k_\pm s)$. The two endpoint conditions require the determinant to vanish. Neither sine can vanish at $s=1$: otherwise both must, and distinct positive integer squares differ by at least 3, contradicting $2b\le2\pi^2$. Thus with $F(x)=\sqrt x\cot\sqrt x$,
$$
F(x_+)=F(x_-)=D,\qquad
F'(x_\pm)=-\tfrac12+(D-D^2)/(2x_\pm).
$$

Both derivatives are strictly negative by differentiation ($\sin k\cos k<k$ for $k>0$). Locally the determinant therefore defines a differentiable branch $b=b(a)$ by the implicit function theorem. Along it the two-sine clamped solution, normalized, has residual norm $b(a)$ by integration by parts. Minimality implies $b'(a)=0$ and thus $F'(x_+)=F'(x_-)$. Consequently $D=0$ or $1$.

For $D=1$, positive roots of $\tan k=k$ start above $\pi$ and successive gaps exceed $\pi$, since $k=j\pi+\arctan k$. This contradicts the squared gap bound. For $D=0$ the only allowed pair is $\pi/2,3\pi/2$, yielding equality and precisely the odd two-sine profile.

**Return to three dimensions.** Equality requires $h_\theta(s)=C(\theta)(\sin(\pi s/2)+\sin(3\pi s/2))$ on the interval almost everywhere. The first moment in $s$ of $h_\theta$ is $-\int u$, independent of direction, and the first moment of this profile is nonzero. Thus $C(\theta)$ is constant. The radial $u_*$ has exactly this derivative profile up to a nonzero constant, by differentiating its plane integral. The norm identity gives uniqueness.

## 3. Removing the extremal source

Let $H=-\Delta$, $J$ be restriction to $B$, $J^*$ extension by zero. Write
$$
K(t)=i\,1_{t>0}J e^{-itH}J^*,\qquad
Q_\lambda=J(H-\lambda-i0)^{-1}J^*.
$$
Also denote by $K$ the convolution operator on $L^2(\mathbb R_t;L^2(B))$. Its kernel has integrable operator norm bounded by $\min(1,|B|(4\pi t)^{-3/2})$ for $t>0$, by unitarity and the free kernel. Away from zero it is continuous in Hilbert–Schmidt norm. With the Fourier convention $e^{it\lambda}$ its multiplier is $Q_\lambda$, seen first by exponential damping. Thus $Q_\lambda$ is compact, norm continuous including at zero and tends to zero in norm as $|\lambda|\to\infty$. Equivalently its integral kernel is
$$
e^{i\sqrt{\lambda+i0}|x-y|}/(4\pi|x-y|).
$$

For a source $g\in L^2(B)$ put $I_\lambda(g)=\operatorname{Im}\langle g,Q_\lambda g\rangle\ge0$. For $\lambda\le0$ the real part of the form is nonnegative by the free spectral representation and continuity. For $\lambda=k^2>0$, integrating plane waves over the unit sphere gives
$$
I_\lambda(g)=\frac{k}{16\pi^2}\int_{S^2}
  \left|\int_B e^{-ik\theta\cdot y}g(y)\,dy\right|^2 d\theta .
$$
If this vanishes, the full outgoing field $u=-(H-\lambda-i0)^{-1}J^*g$ vanishes outside $\overline B$. Indeed expansion of the kernel at infinity gives $O(r^{-2})$ there because the continuous far-field coefficient is zero. Each spherical harmonic coefficient solves the free radial Helmholtz equation outside the ball. Its two independent solutions have leading terms proportional to $e^{\pm ikr}/r$, so the faster decay forces that coefficient to be zero. Local square integrability follows from the kernel, and $(\lambda-H)u=J^*g$ then gives global $H^2$ by Fourier transform.

Set $m_0=2\pi^2$. For such a radiation-free source (1) yields
$$
\|g\|^2-m_0\operatorname{Re}\langle g,-Q_\lambda g\rangle
 =\|(H-(\lambda-\pi^2))u\|^2-\pi^4\|u\|^2 \ \ge\ 0. \tag{2}
$$
Equality for a nonzero source forces $\lambda=9\pi^2/4$, $u=c u_*$ and $g=c m_0\sin(\pi r/2)/r$ in $B$. These data indeed give equality, since the supported solution is outgoing (or by cancellation of the free Fourier multiplier). The integrand
$$
\operatorname{Re}\bar g\,(-Q_\lambda g)-|g|^2/m_0
=|c|^2m_0\sin(\pi r/2)\sin(3\pi r/2)/r^2
$$
is strictly negative on the annulus $E=\{3/4<r<1\}$. This local sign is what gives extra room for nonnegative multiplication potentials.

**Uniform estimate.** There exist $w=1+\epsilon 1_E$ with $\epsilon>0$, $\eta>0$, $\delta>0$ and a finite $C\ge0$ such that for all real $\lambda$ and all $g$,
$$
\operatorname{Re}\langle w g,-Q_\lambda g\rangle
 -\frac{\langle g,wg\rangle}{m_0+\eta}
 -C I_\lambda(g) \ \le\ -\delta\|g\|^2 . \tag{3}
$$

First restrict to $I_\lambda=0$, $\|g\|=1$, and use denominator $m_0$. The unweighted left side is nonpositive. Any sequence approaching zero must have bounded frequencies, by norm decay. Pass to a convergent frequency subsequence and a weak limit of the sources. By norm continuity and compactness the resolvent forms converge, so the limit is radiation-free and has real negative-resolvent form $1/m_0$. It thus has norm one by (2) and the nonpositive-energy case. Convergence is strong and the limit is an extremizer. The annular contribution along such a subsequence therefore tends to a strictly negative number. This proves a uniform strict gap on radiation-free sources for some sufficiently small fixed $\epsilon$: otherwise take $\epsilon=1/j$ and values at least $-1/j^2$. The unweighted terms must tend to zero and the annular terms have liminf at least zero, impossible.

For this fixed weight, a finite penalty $C$ suffices on all unit sources. Otherwise take $C=j$ and left sides with denominator $m_0$ at least $-1/j$. Again frequencies remain bounded, and $I_\lambda\to0$. At a weak limit the resolvent forms converge and the negative weighted norm is weakly upper semicontinuous. The limit must be nonzero since the resolvent contribution was at least $1/m_0-o(1)$. It is radiation-free with nonnegative weighted difference, a contradiction. Finally the norm of $w$ is finite, so increasing the denominator slightly to $m_0+\eta$ preserves a strict gap. This proves (3).

**An elementary comparison.** Pointwise kernel domination gives $\|Q_\lambda\|\le\|Q_0\|=4/\pi^2$. In fact the positive function $\phi(r)=\sin(\pi r/2)/r$ satisfies $Q_0\phi=(4/\pi^2)\phi$ in the ball: extend the right side by $(4/\pi^2)/r$ outside, matching value and derivative and solving Poisson's equation. Weighted Schur testing with $\phi$ gives the upper bound. Thus the direct criterion $\|K\|\|V\|_\infty<1$ by itself gives $R^2\|V\|_\infty<\pi^2/4$, allowing either sign. For nonnegative potentials the explicit part of Theorem 1 is eight times this elementary sufficient constant. This compares two arguments and makes no assertion of a published record.

## 4. A bound on the full time axis

Work on spacetime $L^2$ over the ball, extending the potential by zero to negative times if necessary. For any $u$ in that space let $g=Vu$ and $f=u+K g$. Positivity and the height bound give pointwise
$$
\operatorname{Re}\bar g u\ge |g|^2/(m_0+\eta),\qquad
\operatorname{Im}\bar g u=0 .
$$
Integrate (3) in frequency. Plancherel and $-Kg=u-f$ give
$$
\delta\|g\|^2\le \operatorname{Re}\langle w g,f\rangle+
 C\operatorname{Im}\langle g,f\rangle\le(\|w\|_\infty+C)\|g\|\|f\|.
$$
Thus $\|u\|\le C_0\|f\|$ with a universal constant. The same holds for $sV$, $0\le s\le1$. The inverse of $I+KV$ exists and is causal: start at zero and take finitely many Neumann steps of length less than $1/(1+C_0\|K\|\|V\|_\infty)$. At each invertible step the bound just proved still applies. Operators preserving inputs supported in $[a,\infty)$ for each $a$ retain this property under products, sums and norm limits.

For completeness $A\phi(t)=Je^{-itH}\phi$ maps $L^2_x$ boundedly into this spacetime space. On bounded time intervals $AA^*$ has kernel $Je^{-i(t-s)H}J^*$ bounded by the same integrable majorant with absolute time difference. Young's inequality and exhaustion give the claim. Apply the causal inverse to $f=1_{t\ge0}A\psi_0$. Volterra uniqueness on each bounded interval identifies the output with $1_{t\ge0}J\psi(t)$, so $V\psi$ is square integrable in spacetime. By boundedness of $A^*$,
$$
\psi_+=\psi_0-i\int_0^\infty e^{isH}J^*(VJ\psi)(s)\,ds
$$
converges in $L^2_x$, with the tail controlled by the spacetime tail of the source. Duhamel gives $\|\psi(t)-e^{-itH}\psi_+\|_2\to0$. Unitarity preserves the norm. Local mass of a free $L^2$ wave tends to zero by the dispersive bound and density. This proves Theorem 1, and the same conclusion holds whenever the indicated bounded causal inverse exists.

## 5. Removing fast oscillations on the whole half-line

Continue in unit-ball variables. Suppose a comparison multiplication operator $W$ on the whole time axis has $I+KW$ causally invertible with inverse norm at most $D$. Set $F=V-W$, with $\|F\|_\infty\le L'$ fixed. Suppose $F=\partial_t Z$ in distributions with $\|Z\|_\infty$ small. We claim that $I+KV$ is then causally invertible uniformly in the choice of $W$ subject to fixed $D$ and a fixed bound on $\|W\|_\infty$.

Indeed,
$$
\|K F K\|_{2\to2}=o(1)\qquad(\|Z\|_\infty\to0).
$$
Approximate the time kernel of $K$ in integrable operator norm by a smooth compactly supported kernel $S$ using cutoff and time mollification. The error replacing $K F K$ by $S F S$ is at most $L'\|K-S\|(\|K\|+\|S\|)$ in convolution operator norms. In the form between two $L^2$ inputs, integrate by parts in time between $S^*$ applied to one and $S$ applied to the other. The new bound is $2\|Z\|_\infty\|S\|_{L^1}\|\partial_t S\|_{L^1}$, with operator norms in the kernel integrals. This integration is valid by $H^1$ regularity in time of both outputs, or first on smooth time-compact inputs. Choose $S$ before choosing the tolerance on $Z$.

Write $B_W=(I+KW)^{-1}$ and $D_W=I-WB_W K=(I+WK)^{-1}$. Then $B_W K=K D_W$, and
$$
(B_W K F)^2=B_W (K F K) D_W F .
$$
The square has norm below one for sufficiently small primitive. The Neumann series for the square and the factorization $I+KV=(I+KW)(I+B_W K F)$ give the bounded causal inverse claimed above.

For the block assertion take $W$ to be the piecewise time average over $[jh,(j+1)h)$, $j\ge0$, and extend both coefficients by zero to negative times. Theorem 1 supplies the uniform inverse. The primitive from zero resets at every block boundary and has norm at most $L h$. There is no assumption of periodicity or of a slowly varying sequence of means.

For arbitrary fixed $P\ge0$ as in the statement, use $W=P$ on the full time axis and $V=P$ on negative times. Here are details ensuring the comparison inverse. For each $s\in[0,1]$, $I+Q_\lambda sP$ is Fredholm of index zero by compactness. In its kernel a vector $u$ would equal $-Q_\lambda g$ for $g=sPu$. For $\lambda\le0$ the sign of the resolvent gives $g=0$. For $\lambda>0$, $I_\lambda(g)=0$ by reality. Section 3 gives a supported extension $U$ solving $(H-\lambda)U=-sPU$. Such a solution vanishes: conjugate by $e^{\tau x_1}$ and write $q=e^{\tau x_1}U$. The conjugated left side is
$$
(H-\lambda-\tau^2)q+2\tau\partial_1 q .
$$
The terms have zero real cross product by Fourier transform. Its norm is at least $2\tau\|\partial_1 q\|$, at least $\pi\tau\|q\|$ by interval Poincaré. Taking $\tau>\|P\|_\infty/\pi$ proves $U=0$. Thus the inverse multipliers exist uniformly in $\lambda,s$ by compactness of bounded parameter sets and high-frequency decay. Plancherel and the same homotopy as in Section 4 give a bounded causal inverse. This completes Theorem 2.

For example a constant high mean profile plus a fixed bounded periodic zero-mean modulation preserving nonnegativity is covered after sufficiently rapid time rescaling. More generally the modulation need only have a bounded time primitive before rescaling. Theorem 2 gives no universal cutoff frequency independent of the amplitude or comparison inverse. Neither theorem rules out every drive at large height and intermediate time scales.
