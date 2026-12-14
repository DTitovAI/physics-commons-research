# Removing the height gaps by letting the receiving wave turn

This is a separate existence result for the **same fixed drive in every height experiment**. It does not follow by repeating one vertical period. We use [the equations, notation and reduction](proof.md), in particular the option (17) of purely mechanical forcing. The limiting height windows for an individual wave in (7) are compatible with this result because other directions participate.

## 1. Statement

Fix **any** $\rho>2+\sqrt3$, $\gamma>0$, and $J>\gamma^2/\sqrt C$ with $C$ from (3). Use (2) or (17). For all sufficiently large $F,H$, sufficiently large $L/F$ with integer $L$, and sufficiently small positive $\nu\ge F^{-1/50}$, there is a smooth exact two-phase solution of the full forced equations with simultaneous steady input to both sides of the unit forcing scale. The same parameters admit a growing perturbation of the pump in the selected ladder. Both conclusions hold for **every** such height. The bounds on how large or small the parameters have to be may depend on $\rho,\gamma,J$.

In the joint limit $F,H,L/F\to\infty$, $\nu\to0$, there is a choice with the center powers (5)–(6) at $D=0$, up to $o(1)$. In particular the input fraction to low total wavenumbers tends to
$$
                 \frac{1-\gamma^2/(J\sqrt C)}{\rho}>0 .             \tag{18}
$$
The same fraction enters a horizontal ball of radius tending to zero, with a receiving wave of nonzero horizontal and vertical wavenumber. The selected horizontal length in physical space is comparable to
$\min(H,F^{1/200})$ in the construction, with constants depending on the fixed parameters. The small power of $F$ is only a sufficient choice. The receiving **total** wavenumber tends to $m_*$, strictly between zero and one. These are input statements, without a scale-locality condition or an assertion of a developed inertial range.

## 2. An arc of exact resonances before rounding

Let $j$ be a nearest integer to $m_*H/(2\pi)$, $m=2\pi j/H$. Then $|m-m_*|\le\pi/H$ and $j\ge1$ at large height. Set
$$
     \delta=\max\{A/H,F^{-1/200}\},\qquad
     1+\delta^2\le z\le1+2\delta^2,\qquad
     R(z)^2=\frac{z^2-1}{\rho^2-z^2},
$$
where $A$ is a large fixed constant. Use $q=(p,m)$, $s=K-q$ with the horizontal two-vector $p$ satisfying
$$
   |p|=mR(z),\quad |e_1-p|=mR(\rho-z),\qquad
   p_1=(1+|p|^2-|e_1-p|^2)/2,\quad p_2>0.                            \tag{19}
$$
Indeed $m_*R(\rho-1)=1$, $|p|$ is bounded above and below by positive constants times $\delta$, and $|p_1|\le C_1(\pi\delta/A+\delta^2)$. Choose $A$ sufficiently large and then $\delta$ sufficiently small to have $|p_1|\le |p|/2$. Thus the whole interval is feasible. These are exact real-vector resonances since $w(q)=z$, $w(s)=\rho-z$. They approach the polarizations in Section 3 using the smooth choice of Section 6. The tunable frequencies are not assumed to be rational.

## 3. Selecting a point uniformly away from secondary resonances

For $M=|n|+|l|\ge1$, the squared horizontal length at $nK+lq$ is
$$
 D_h=n(n+l)+m^2[l(n+l)R(z)^2-nlR(\rho-z)^2].
$$
Write $T=n\rho+lz$. The square difference of frequencies multiplied by $|nK+lq|^2$ equals
$$
       (T^2-\rho^2)D_h+(T^2-1)l^2m^2.                                \tag{20}
$$
Multiplication by $(\rho^2-z^2)(\rho^2-(\rho-z)^2)$ makes (20) a polynomial of degree at most six. If $nl(n+l)\ne0$, at least one of its values at $-\rho,2\rho$ has absolute value bounded below independently of $n,l,m,\delta$ for fixed $\rho$ and $m$ near $m_*$. At the first point only the term in $R(z)^2$ survives. Apart from nonvanishing factors depending on $\rho,m$ it is
$l(n+l)((n-l)^2-1)$. At the second point only the term in $R(\rho-z)^2$ survives, with integer factor $-nl((n+2l)^2-1)$. Vanishing of both would give two signs differing by $3l$, impossible for a nonzero integer $l$. For $nl(n+l)=0$ the vector is an integer multiple of $K,q$ or $s$. Its wave frequency is unchanged in magnitude by integer dilation, whereas $T$ scales linearly. Thus those modes obey a constant gap apart from the six intended polarizations. For the slow branch the polynomial $T$ itself has a uniformly nonzero value at one of $-\rho,2\rho$ for every nonzero pair.

A real polynomial $P$ of degree at most six with such a lower bound at either test point satisfies
$$
   |\{z\in[1,1+2\delta^2]:|P(z)|<a\}|\le C_2 a^{1/6}.
$$
In fact from a sublevel set of positive length $b$ one can pick seven points separated by $b/15$ by successively removing intervals of length $2b/15$. Interpolate at these seven points and evaluate at the test point to bound its modulus by $C_\rho a b^{-6}$. This proves the inequality without assumptions on the leading coefficient.

Remove the bad sets at $a=c_1\delta^{12} M^{-18}$ for each polynomial. Since there are $O(M)$ polynomials on each shell, the removed length is at most $C_3 c_1^{1/6}\delta^2\sum_{M\ge1}M^{-2}$. Choose $c_1$ small enough to leave a point in the interval of (19). Dividing (20) by the bounded clearing factors, by the squared length at most $C_4 M^2$ and by the opposite frequency factor at most $C_5 M$, we obtain
$$
            |T-\tau w(nK+lq)|\ge c_2\delta^{12} M^{-21}               \tag{21}
$$
for all the complementary polarizations, including the slow ones.

## 4. Persistence on the lattice and the two power inputs

Round $p$ to the nearest horizontal lattice vector $p_L$ and write $q_L=(p_L,m)$. The height is unchanged. Use the temporal phase $Fz+\sigma$ for this daughter, with the **unrounded** selected $z$. Physical wavevectors $nK+lq_L$ have lengths uniformly comparable to $M$ since $m$ stays away from zero, and their frequencies change from those in (21) by $O(1/L)$. After multiplication by $F$, the error is $O(F/L)$, also at the carriers. The horizontal wavenumber of the daughter remains comparable to $\delta$.

For $M\le F^{1/24}$ the ratio of $1+M$ to the lower bound $c_2 F\delta^{12}M^{-21}$ is at most
$$
               C F^{-1+12/200+22/24}=C F^{-7/300}.
$$
This absorbs the bounded frequency adjustment times $l$ and the rounding error. Above that cutoff the viscosity bound gives $M/(\nu |nK+lq_L|^2)\le C F^{-1/24+1/50}$. Thus (13) holds with $F^{-1/50}$ in place of $F^{-1/40}$, including the needed derivatives in $\sigma$. These constants are independent of the selected height. No smooth selection of $z$ as height varies is needed.

The analytic contraction of Section 4 now gives the three carrier equations with $C^1$ error $O(\delta+\nu+F/L+F^{-1/50})$ from (10) at $u=0$. Use the positive root of (14), $\sigma=0$ and $Q=\sqrt y>0$ in the limit. The elimination of $P,S$ is invertible, the imaginary equation has derivative $2\gamma$ in $\sigma$, and $\partial_yG>0$. These are precisely the invertibility conditions for the ordinary six-real-variable implicit function theorem after checking $2\sqrt y>0$. They persist for the perturbed equations regardless of small complex changes of coupling phase. This yields the exact solution. On the linear ladder use temporal shift $Fz$ and (21) for $l=1$. Equation (15) at $D=0$ has a simple positive root $-\gamma+\sqrt C J/\gamma$, which persists by the same elimination and analytic zero counting as in [the linear test](linear.md).

Finally each unforced mode again has input equal to its full dissipation. The carrier limits and the error tending to zero in the analytic norm give (18) and the upper-band fraction $d$ times (18). The horizontal cutoff may be taken equal to $2|p_L|$, since it includes the low carrier and excludes the other two, while all noncarrier dissipation is $o(1)$. The purely pumped solution continues to exist. Its nonlinear flux is zero at every height. Nothing here implies that the saturated state selected by generic perturbations is the branch just proved, or that below some height all solutions carry energy only to smaller scales.
