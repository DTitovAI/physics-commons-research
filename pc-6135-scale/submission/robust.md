# A real-space stability theorem for a 12–6 well with additional attraction

Denis Titov · [PC-6135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6135) · [Notation and comparison theorem](proof.md) · [Computer-assisted lemma](window.md)

## 1. The direct test

Use units in which the unperturbed 12–6 pair minimum is at distance one with depth one. Take the following planar family of identical-particle interactions in free space,
$$
 V(r)= r^{-12}-2r^{-6}-\sum_{j=1}^m\frac{c_j}{r^{s_j}+\ell_j^{s_j}}+w(r^2),
 \quad 3\le s_j\le4,\quad \ell_j\ge0,\quad c_j\ge0,\quad
 \sum_j c_j\le1/3 .                                                   \tag{14}
$$
The sum may be empty. Take **any** real smooth profile on $y>0$ with
$$
 w(y)=0\quad(y\ge25/16),\qquad
 |w|\le1/40,\qquad |w'|\le1/12,\qquad w''\ge-1 .                         \tag{15}
$$
Derivatives in (15) are with respect to squared distance. The changes can have either sign. The local change can act at the well, including on the force. There is no imposed relation between its value and its derivative, no prescribed lattice pressure and no transform requirement on $w$. These conditions describe perturbations supported up to distance $5/4$. The other attractions may have infinite range.

**Theorem.** Each such interaction is smooth for $r>0$, stable, has a repulsive core and exactly one attractive well, and attains the finite free minimum for every particle count. The triangular energy per site has a unique minimizing spacing $19/20<d<1$. In coordinates rescaled by this *fixed* $d$ set
$$
 \beta=2d^{-6},\quad A_*=\frac{\beta Z_6}{2Z_{12}},\quad
 M(r)=A_*r^{-12}-\beta r^{-6}.
$$
For every finite set $X$ of distinct points,
$$
 \boxed{\quad E_V(X)-N e_V(d)\ \ge\
      \tfrac1{20}\big(E_M(X/d)-N e_M(1)\big)\ \ge0 .\quad}             \tag{16}
$$
The minimum is $N e_V(d)+o(N)$. For each fixed local weak neighborhood of the rotated counting measures of $d\Lambda$, all but $o(N)$ particle centers of **any** sequence with excess $o(N)$ give a translate in that neighborhood. In particular, for every sequence of exact minimizers, one can translate at particles and pass to a subsequence to obtain the counting measure of a rotated $d\Lambda$ without rescaling. Its full period group has rank two. The assertion concerns local order in the large-particle limit. It does not assert that every finite minimizer is a lattice patch.

## 2. Locating the scale without prescribing a pressure

The rings with triangular coordinates $\max(|i|,|j|,|i+j|)=m$ have $6m$ points at squared distance at least $3m^2/4$. Keeping the six first points exact and bounding $\sum_{m\ge2}m^{1-u}$ by $2^{1-u}+2^{2-u}/(u-2)$ gives
$$
 Z_3<13,\quad Z_4<16,\quad Z_6\le20/3,\quad Z_{12}\ge6 .
$$
At $d\in[19/20,1]$ the local profile samples only the first shell. With $D=\ell^{s}$, $\nu=s/2$, the derivative of $-(y^\nu+D)^{-1}$ is nonnegative and at most $\nu y^{-\nu-1}$. Consequently
$$
 d e'_V(d)=6d^{-12}(Z_6d^6-Z_{12})+T(d)+6d^2w'(d^2),
 \qquad 0\le T(d)\le(26/3)d^{-4}.
$$
Termwise differentiation on this interval is justified by the power bounds and the support. At $d=19/20$ the expression is negative even with the upper bounds on the last two terms. At 1 it is positive since the norm-three shell alone gives $6(Z_6-Z_{12})\ge36(1/27-1/729)>1/2$. Choose any zero in between. The comparison below will prove it is the unique minimizing spacing.

For completeness the unique pair well follows by a different calculation. For $y\le11/10$ the second derivative of each added unit attraction in $y$ is at least $-\nu(\nu+1)y^{-\nu-2}$. Therefore
$$
 y^8\frac{d^2}{dy^2}V(\sqrt y)
 \ge42-24(11/10)^3-2(11/10)^5-(11/10)^8>0.
$$
The first derivative starts negative. On $11/10\le y\le25/16$ the 12–6 part has derivative at least $3(16/25)^4(2-2(10/11)^3)>1/12$. Beyond this interval the local correction is zero and all derivatives of order one being added are nonnegative. The energy tends to zero from below. This proves the shape claim.

## 3. Splitting the energy at the actual spacing

Below $s=(r/d)^2$ is the variable in a radial profile, distinct from the exponents $s_j$. Write
$$
 V(d\sqrt s)=d^{-12}s^{-6}-\beta s^{-3}-f(s)+\lambda g(s),
 \quad \lambda=\beta/12,\quad g(s)=w(d^2s)/\lambda .
$$
Since $\lambda\ge1/6$, $d<1$ and $(25/16)d^{-2}<7/4$, the bounds of the [local lemma](window.md) hold. Let $b=g'(1)$. Write $P(t)=t\sum_z'n e^{-tn}$ as in [the comparison](proof.md). The extra attraction $f$ has a signed density $h$ satisfying (1) there for $k=5$. For $\ell_j>0$ this follows from [§3 of the examples](families.md) after changing length and strength. For $\ell_j=0$ the unit density is $t^{s_j/2-1}/\Gamma(s_j/2)$ up to a positive multiplier and the assertion follows by integration. All the exponents in the density bound lie strictly between 1 and 6.

For a Laplace density or measure $\mu$ write $\mathcal P(\mu)=\int P(t)\,d\mu(t)$. This is minus the sum of $n$ times the profile derivative at $n$. A term $s^{-6}$ has pressure $6Z_{12}$ and $\mathcal P(\psi_t)=6$, where $\psi_t$ is the normalized Gaussian in the local lemma and the notation also denotes its atomic measure. The stationary equation reads
$$
 6d^{-12} Z_{12}-3\beta Z_6-\mathcal P(h)=6\lambda b .
$$
In particular the following identity is exact, with no small remainder,
$$
 \begin{aligned}
 V(d\sqrt s)={}&M(\sqrt s)+R(s)+\lambda J(s)+\lambda D(s),\\
 R(s)={}&\frac{\mathcal P(h)}{6Z_{12}}s^{-6}-f(s),\\
 J(s)={}&8\psi_8(s)+(b-8)\psi_4(s)+g(s),\\
 D(s)={}&b\,s^{-6}/Z_{12}-8\psi_8(s)+(8-b)\psi_4(s).
 \end{aligned}                                                        \tag{17}
$$
All four terms have zero total pressure at spacing one. The residual $R$ has nonnegative excess by (3)–(5) of [the comparison](proof.md) at spacing one, including $R=0$ for an empty sum. The same holds for $J$ by the [local lemma](window.md). It remains to compare $M+\lambda D$ to $M$.

## 4. A quantitative reserve of pressure

Define the cumulative distribution of an integer-shape gamma variable by
$$
 F_i(u)=1-e^{-u}\sum_{j=0}^{i-1}u^j/j!,\qquad
 L_p(u)=Z_{2p}^{-1}\sum_z' n^{-p} F_{p+1}(nu).
$$
Then $L_p$ is the pressure fraction below $u$ for $s^{-p}$, by integrating $P(t)t^{p-1}/\Gamma(p)$. The cumulative **negative** pressure $K(u)=-\int_0^u P(t)\,d\mu(t)$ for $M$ is
$$
 K_M=3\beta Z_6 (L_3-L_6).
$$
Tilting the normalized weights $n^{-6}$ by $n^3$ increases the expectation of $F_4(nu)$ since both functions of $n$ are increasing. This follows by the nonnegative covariance obtained from two independent copies. Keeping the first shell in the remaining difference gives
$$
 L_3-L_6\ge (6/Z_{12})\,D_0(u),\quad
 D_0=F_4-F_7=e^{-u}(u^4/24+u^5/120+u^6/720).
$$
In particular $K_M\ge18\beta D_0$. For $M+\lambda D$ the exact change of $K$ is
$$
 \lambda\left[-48\,{\bf1}_{[4,8)}(u)+
 6b\big({\bf1}_{[4,\infty)}(u)-L_6(u)\big)\right].                    \tag{18}
$$
Endpoint conventions for the two atoms are immaterial to integration against the Gaussian derivative.

* For $4\le u\le8$, $D_0(u)>1/4$. Its derivative changes from positive to negative at $u^3=120$, so checking both endpoints suffices. The loss is at most $51\lambda$.
* For $0<u<4$, $F_7(nu)\le F_4(nu)\le n^4 F_4(u)$ by the gamma integral. Also $F_4(u)\le2D_0(u)$ by summing the exponential series starting at degree seven. Relative to the sixth term the remainder is bounded by $(4/7)/(1-4/8)$, while degrees five and six contribute at least $1+6/4$ times the sixth term. Thus $L_6\le (16/3)D_0$ using $Z_4<16$. The loss is at most $3\lambda L_6$.
* For $u\ge8$, $1-L_6\le1-F_7(u)\le2D_0(u)$. Indeed the sum of terms of degrees zero through three is less than the term of degree four at 8 and their relative sizes decrease. The loss is at most $3\lambda(1-L_6)$.

Hence $K_{M+\lambda D}\ge K_M/20$ everywhere. In the middle range the retained fraction is at least $1-51/(12\cdot18/4)=1/18$. [Exact scalar checks](bounds.py) cover these inequalities and §2. Applying the monotone Gaussian excess identity (5) in [the comparison](proof.md) now proves (16). The two extra atoms do not affect absolute integrability, and the identity follows by the same subtraction of a constant and Fubini for the signed measure.

## 5. Consequences and two tests of the size

Inequality (16) gives stability. The divergent core and eventual negativity give attainment by the finite-cluster argument of [§4](proof.md). Taking triangular patches at any other fixed spacing shows that its energy per site is strictly larger by the strict minimum for $M$. Patches at $d$ give the matching upper bound. The pure-power defect result of [Sun and Hu, v2, Theorem 1.4](https://doi.org/10.5281/zenodo.25620121) transfers by (16). Apply the same increasing-window construction as in §4 of the comparison paper. This proves the claims for every sequence, without requiring a preferred orientation or a unique finite minimizer.

Here are smooth local changes attaining the value bound and moving the actual spacing. Start with a trapezoid $T$ of height $1/16$ supported on $[0,1/2]$, rising linearly for $1/10$, constant for $3/10$ and falling linearly for $1/10$. Convolve it with any nonnegative smooth mollifier of integral one supported in $[-1/100,1/100]$ to obtain $T_0$. Let
$$
 w(y)=\pm\int_y^\infty T_0(v-u)\,dv .
$$
It satisfies (15) for both shifts below. Its absolute value is at most the trapezoid area $1/40$, its absolute slope at most $1/16$ and its absolute curvature at most $10/16$.

* For $u=1.02$ it is exactly $\pm1/40$ on all possible first-shell arguments, with zero slope. All other shells are unchanged. The spacing stays the same and the minimum bulk energy per particle changes by **exactly $\pm3/40$**.
* For $u=.78$ the slope is $\mp1/16$ on all possible first-shell arguments. Take no extra powers. The spacing now satisfies $Z_6d^6-Z_{12}=\pm d^{14}/16$, with the two signs moving in opposite directions from the unperturbed value. Both roots exceed $.98$ by $6-(20/3)(.98)^6>(.98)^{14}/16$ and the sign at 1 from §2. Since the derivative of $Z_6d^6$ is at most 40 below 1, each moves by more than $(.98)^{14}/640>1/1000$. Thus the two allowed changes move the spacings **more than $1/500$ apart**.

The bounds are sufficient and have dimensionless mechanical consequences. We make no empirical claim for a named material.

## 6. A test at the actual equilibrium shell

The one-sided bound in (15) permits a response that is unbounded in the usual two-sided curvature norm. For a fixed choice of the tails in (14) let $d_0$ be the minimizing spacing with $w=0$. Put $a=1/16$ in this paragraph only. Let $p$ be a nonnegative even smooth function supported on $[-1,1]$ of integral one with $p(0)>0$, and $p_\delta(x)=p(x/\delta)/\delta$. For $0<\delta<a$ choose
$$
 u(x)=-\tfrac12(a-|x|)_+^2,\qquad
 w_\delta(y)=(p_\delta*u)(y-d_0^2).
$$
Then $|w_\delta|\le a^2/2$, $|w_\delta'|\le a$ and the support is inside $(0,25/16)$. In distributions,
$$
 u''=-{\bf1}_{(-a,a)}+2a\,\delta_0
$$
where $\delta_0$ denotes the unit point mass. Hence $w_\delta''\ge-1$. Evenness gives $w_\delta'(d_0^2)=0$, so $d_0$ remains a stationary spacing in the proved interval and (16) shows that it is still the unique minimizing spacing. But
$$
 w_\delta''(d_0^2)=-1+2a p(0)/\delta\longrightarrow+\infty .
$$
The triangular energy per particle has second derivative at $d_0$ increased by exactly $12d_0^2 w_\delta''(d_0^2)$, by the six first neighbors. Thus even at a sampled shell the new theorem has no uniform upper bound on curvature and retains the same fraction in (16). The special centering here isolates this effect. The theorem itself imposes no such centering.

## 7. A separated range for every local profile, including the critical tail

Denote by $d_c$ the spacing in (14) with the one additional attraction $-cr^{-3}$, keeping any $w$ in (15). We obtain the simultaneous bounds
$$
 0.988<d_0<0.993,\qquad 0.968<d_{1/3}<0.972 .                          \tag{19}
$$
In particular $d_0-d_{1/3}>0.016$ throughout the entire class. The bounds work even for different allowed profiles at the two endpoints. At $r=1$ the added attraction is one third of the original pair well depth. This special case uses three distinct inverse powers before allowing any smooth local change.

For verification, the exact scaled derivative in §2 is now
$$
 6d^{-12}(Z_6d^6-Z_{12})+(3c/2)Z_3d^{-3}+6d^2w'(d^2).
$$
The last term has absolute value at most $d^2/2$. [spacing.py](spacing.py) sums the first 80 rings in §2 with integer lower and upper bounds for each squared norm and its multiplicity. For $Z_j$, $j=3,6,12$, the remaining sum is bounded by $6(4/3)^{j/2}80^{2-j}/(j-2)$ using the decreasing power integral. At $j=3$ use $(4/3)^{3/2}<8/5$ and integer square roots to enclose the included terms. The [integer signs](spacing.txt) are negative at each left endpoint and positive at each right endpoint even in the adverse direction of the local force. The intermediate value theorem and (16) prove (19). The same computation, without $Z_3$, gives the three narrower brackets for §5 and the pure well, using the exact slopes.

There is also a change in the order of the minimum excess over the bulk energy. For $c=0$ it is of order $\sqrt N$ by (16) and the upper patch bound. For $c=1/3$ the term $R$ in (17) is itself a pure matched 12–3 potential with attractive coefficient $d^{-3}/3>0$. Its excess was retained with coefficient one in (17). Hence [Sun and Hu, v2, Theorem 1.5](https://doi.org/10.5281/zenodo.25620121) gives a lower bound of order $\sqrt N\log N$. The matching upper bound follows from the patch count in [§5 of the comparison](proof.md). Both conclusions hold for every local change (15).
