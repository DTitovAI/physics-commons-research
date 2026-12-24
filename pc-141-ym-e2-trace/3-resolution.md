# Part III. How close to a gap can a gapless law look?

## 1. A sharp distinction at infinite time

Use $G,B,P,\alpha$ from [Part II](2-tail.md). In fixed units let $h$ be any nonnegative locally bounded function on $[1,\infty)$ with $h(t)=o(t)$. Let $L(t)$ be any positive function tending to infinity, however slowly. Prescribe any finite list of linear readings of separated connected tensor two-point functions. This includes arbitrary components, spacetime derivatives and smooth compact smearings off the diagonal. Use Euclidean readings with support a positive distance from coincidence. Split complex readings into real and imaginary parts.

There is one fixed gapped reference tensor in the spectral class below. For any such list and functions there is a **gapless** tensor in the same class, agreeing exactly on the list and on the selected trace ultraviolet coefficient
$$
 \lim_{r\downarrow0} r^8\log^2(1/r)\,G(r)=9/\pi^4 .               \tag{10}
$$
It has no mass-zero atom. Simultaneously, for all sufficiently large $a$,
$$
 G(a)=o(e^{-h(a)}),\qquad
 \frac{aB(a)}{G(a)}\le L(a),\qquad
 \lim_{a\to\infty}\frac{aB(a)}{G(a)}=\infty.                    \tag{11}
$$
Every fixed normalized compact trace reading also decays as $o(e^{-h(a)})$ when translated by $a$. None has a strictly positive exponential rate. One law is built for each prescribed pair $h,L$. There is no claim that one gapless law beats all such envelopes simultaneously.

In particular even $h(a)=a/\log(e+a)$ together with $B(a)/G(a)\le\log\log(e^e+a)/a$ eventually can hold with edge zero. In (8) a bounded $aB/G$ along an unbounded sequence suffices, whereas any diverging allowance over all large times can fail.

**Scope.** These tensors are local, symmetric, conserved fields with positive metric and the specified trace coefficient. They are pure improvements, so their charges do **not** generate translations. This tests a deduction from two-point axioms and (10). [Part IV](4-charge.md) separately tests finite readings for genuine translation generators. Neither construction is a competing Wilson reconstruction.

## 2. Building the reference

Use a generalized free scalar $\varphi$ with positive squared-mass measure $\alpha$ and set $T_{\mu\nu}=(\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)\varphi$. The trace law is $d\rho=9s^2d\alpha$. The construction is the symmetric Fock field over the direct integral of scalar one-particle spaces with shell measures as in Part I. Positive polynomially bounded measures give tempered vacuum two-point functions. Locality follows by integrating the free commutators, supported in the causal cone, against this measure. Differentiation preserves locality, and derivatives commute to give conservation. The vacuum is the only invariant line since no one-particle state has zero energy and energies add. The tensor is unchanged in these respects upon any of the positive measure modifications below.

Take
$$
 d\alpha_0(s)=\frac{1}{384\pi^5}\,\mathbf 1_{s\ge1}\frac{ds}{\log^2(e+s)}.
$$
The trace edge is one. For (10) substitute $v=rE$, $u=r^2s$ in (5). The factor multiplying $e^{-v}u^2\sqrt{v^2-u}$ on $r^2\le u\le v^2$ after scaling is
$$
 \frac{18\pi}{384\pi^5}\,\frac{\log^2(1/r)}{\log^2(e+u/r^2)}.
$$
For $u\ge r$ the logarithmic ratio is bounded by one and tends to $1/4$. For $u<r$ the integral is $O(r^3\log^2(1/r))$ by $\sqrt{v^2-u}\le v$. Finally
$\int_0^\infty e^{-v}\int_0^{v^2}u^2\sqrt{v^2-u}\,du\,dv=7!\,16/105=768$.
This gives (10). A finite signed perturbation on a bounded mass interval affects $G(r)$ by at most $O(r^{-2})$ since $F_0(r,m)\le r^{-2}$.

## 3. A tail with arbitrarily slow loss of a positive apparent threshold

Write $G_0$ for the reference, and $G_m,B_m$ for the pair due to unit $\alpha$ weight at $m^2$, $m>0$. By (4) and the energy support, for $a\ge1$,
$$
 R_m(a)=\frac{aB_m(a)}{G_m(a)}
 \le\int_0^\infty (1+u/a)^3 e^{-mu}du
 \le C_m=m^{-1}+3m^{-2}+6m^{-3}+6m^{-4}.
$$
In particular $C_m\le16$ for $m\ge1$. Put $m_n=1/(n+1)$ for $n\ge1$ and choose increasing $A_n\to\infty$ so $L(a)\ge2C_{m_n}$ for all $a\ge A_n$. Choose strictly positive weights $w_n\le 2^{-n}$ so small that
$$
 w_n\sup_{a\ge1}e^{h(a)}G_{m_n}(a)\le 2^{-n},\qquad
 w_n\sup_{1\le a\le A_n}\frac{aB_{m_n}(a)}{G_0(a)}\le2^{-n}.
$$
The first supremum is finite by fixed positive mass and sublinear $h$. The second is over a compact interval with a positive denominator. The first bound and dominated convergence give the little-oh bound for the sum. For any fixed test $f$, $G_f(a)\le\|f\|_1^2G(a)$ by the shell formula. All tests see the low sequence by Part I.

Add $\lambda\sum_n w_n\delta_{m_n^2}$ to $\alpha_0$ with $0<\lambda\le1$, allowing a compensating adjustment on $2<s<3$ leaving the high-mass law between $\alpha_0/2$ and $3\alpha_0/2$. For $a$ with $L(a)\ge32$, all high masses and all terms with $A_n\le a$ have $R_m(a)\le L(a)/2$. The remaining terms together contribute at most $G_0(a)$ to $aB(a)$, hence at most $2$ to the ratio. This proves the upper bound in (11). Its divergence follows from (8), since every new mass has positive weight. The high-mass part retains exponential decay.

## 4. Exact finite matching

Let $v(s)$ be the real vector of the chosen readings from one unit of $\alpha$ at $s$. Its components are continuous and bounded on $[0,1]$ and real analytic for $s>0$. For instance the scalar kernel at distance $r>0$ is proportional to
$$
 \int_0^\infty u^{-2}\exp(-su-r^2/(4u))\,du .
$$
This heat-kernel expression follows by the Gaussian integral for the Euclidean propagator. Spacetime derivatives introduce only coordinate factors and extra inverse powers of $u$. On separated compact sets convergence is uniform down to $s=0$ and holomorphic for $\Re s>0$. These statements give the claims for tensor components and all the stated readings.

Let $U$ be the span of $v(s)$ for $2<s<3$. Every linear functional annihilating $U$ annihilates the vectors at **all** positive masses by analyticity. Thus $b=\sum_n w_n v(m_n^2)\in U$. Put
$$
 H=\int_{(2,3)}v(s)v(s)^T\,d\alpha_0(s).
$$
Its restriction to $U$ is strictly positive by continuity and full support there. Subtract $\lambda\,\mathbf1_{(2,3)} v(s)^T(H|_U)^{-1}b\,d\alpha_0(s)$ from the high-mass law. In dimension zero use zero adjustment. This subtracts exactly $\lambda b$ from the readings. The density multiplier is bounded so a sufficiently small positive $\lambda\le1$ gives the required two-sided control. Both the edge and (10) survive. Any defined ratios of listed readings agree as well.

## 5. The other endpoint of the decay estimate

In the same spectral class no universally better power than $6+2\ell$ in Part II §5 follows, even with (10) and the same finite data. In fact for a fixed nonzero $f$ and any specified $\epsilon(t)>0$ tending to zero we can violate $G_f(t)=O(\epsilon(t)t^{-6-2\ell})$. Choose increasing $t_n\to\infty$, $t_1>1$, so $\epsilon(t_n)<2^{-2n}$. Instead of §3 add $\alpha$ weights $\lambda 2^{-n}$ at $m_n=1/t_n$ and compensate by §4. The scaled ball in the lower bound of (9) has $e^{-t_n E}$ bounded below there. Including $9m_n^4$, the single new shell gives
$$
 t_n^{6+2\ell}G_f(t_n)\ge c_f\lambda 2^{-n}
$$
for all large $n$. This proves the assertion. The example here and the fast example in §3 are different laws.
