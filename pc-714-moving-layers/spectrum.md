# 8. Sharp budgets for the whole spectrum and cumulative transfer across the carrier

We give a positive-time refinement of [Section 6](centering.md) and a second use of its lower bounds. Write $k=Ne_3$. For clarity put
$$
 E_p(t)=\tfrac12\mathbb E|\widehat u_p(t)|^2,\quad
 E_{\le R}(t)=\sum_{|p|\le R} E_p(t),\quad
 W_R(t)=\sum_{|p|\le R}\nu |p|^2 E_p(t).
$$
Set
$$
 I_R(t)=E_{\le R}(t)-E_{\le R}(0)+2\int_0^t W_R(s)\,ds . \tag{25}
$$
This is net nonlinear input to the closed ball, integrated from time zero, by the finite set of mode equations. The opposite sign corresponds to outward flux.

Fix $0<\tau_0\le T$, a finite $A\ge1$ and a sufficiently small **fixed** error tolerance. In the class and information model of Sections 1 and 4–7 the orders in (19), $D\asymp\sqrt N$ and maximum moment degree $\asymp N$, suffice together for all of the following, uniformly on $[\tau_0,T]$:

1. the entire expected spectrum in $\ell^1$ over physical modes,
2. the second product $\mathbb E[u(X,t)\otimes u(Y,t)]$ in $L^2_{X,Y}$, also in $L^1_X$ on $Y=X+r$ uniformly in $r$, and the corresponding centered products including Reynolds stress,
3. $I_R(t)$ in supremum over all $0\le R\le AN$.

Each order is necessary separately for the spectrum and for the transfer, already for $E_{\le N}(t_*)$ or $I_N(t_*)$ at any fixed $0<t_*\le T$. The same lower bounds apply to the carrier pair energy at $t_*$. For centered stress, necessity in space-time norm was proved in Sections 6–7, and the arguments below also give pointwise-in-time necessity at $t_*$. Constants may depend on the fixed target, $T,B,A$ and positive time. The estimates are uniform as $\kappa$ ranges over $[1,4]$. They do not concern instantaneous flux or all radii much larger than $N$.

## Positive-time upper bounds

The auxiliary sum in [Section 4](observation.md), applied to (4) including the free term, gives, for almost every time,
$$
 \sum_{h,r}(1+r)^{-2}|V_t|_{h,r}\le C_B .
$$
Let $V'$ use the observation schedule there. For any integer $K\ge1$ the sum norm of $V-V'$ on blocks $r\le K$ is Lipschitz in time with constant $C_B(1+K)^2$ and has time integral at most $C_B D^{-2}$ by (13). Average backwards for time $1/((1+K)D)\le\tau_0$. This bounds the sum at any $t\ge\tau_0$ by $C_B(1+K)/D$. The tail of either profile above $K$ costs at most $C_B/(\sqrt{\tau_0}K)$ by the $\sigma$ term in Section 2. The same estimate with a factor two covers cutting angular harmonics inside a block. Moreover $\sum_{h,r}r|V'|_{h,r}\le C_B/\sqrt{\tau_0}$.

Thus evaluation at a common real phase, phase interpolation, and the degree-$J$ approximation from Section 6 give an $L^2_X$ velocity error at most
$$
 C_{B,\tau_0}\left(e^{-c_BN}+(1+K)/D+K^{-1}+ND^{-2}
                 +(1+K)e^{C_BNK}2^{-J}\right). \tag{26}
$$
Here the approximation uses only $|n|\le K$ for the final evaluation. Choose $K$ fixed large enough, $D$ a large multiple of $\sqrt N$, and $J$ a large multiple of $N$. Products need degree $2J$. For integrated velocity error on the **whole** interval $[0,T]$ use (20) and its proof. Error in energy sum norm follows by Cauchy–Schwarz and Parseval. The two-point estimates use the product difference identity and either tensor product norms or translation invariance of the spatial $L^2$ norm, without any statistical homogeneity assumption. The same estimates apply to mean products. The polynomial forecast has finite spatial support at each finite order.

For (25), the time-integrated spectral error suffices for the integral because $\nu|p|^2\le4A^2$ there. At time zero the measured coefficients suffice for $|p|\le AN$ up to $o(1)$ total energy error. Indeed such indices in the original bands have $|n|\le A+1$ and all are measured when $P e^{-|h|/4}\ge A+1$, where $P=D/C_0$. The others have exponentially weighted slow tail bounded by (1), tending to zero as $P\to\infty$, plus the exponentially small physical remainder. No claim is made for uniform recovery of the entire initial spectrum.

## Spatial lower bound at a single radial cut

Use the hidden block of [Section 7](hidden.md). For each of its samples compare to the carrier alone. The same time-averaging argument just used with $d$ in place of $D$ and (13) shows that the profile difference at a **common** real phase costs $o_N(1)$ in velocity at every fixed positive time. The replacement error is also $o_N(1)$ in integrated velocity on $[0,T]$ by Section 7. The same applies to energies and to $W_N$ since the multiplier on its ball is bounded. Consequently use $e_2 H$ in the notation of Section 7.

Total energy of $H$ is $a^2 e^{-2\kappa t}/4+O_B(e^{-cN})$, since the double-angle integral is exponentially small by the contour argument of Section 3. Off the carrier pair the leading scalar term is
$$
 \tfrac12 a^3 e^{-\kappa t} Z(t)
  \big[\cos((k-m)\cdot X)-\cos((k+m)\cdot X)\big].
$$
It has an $L^2_X$ remainder $O_B(a^4)$. Exactly one displayed pair is outside the ball since $|k\pm m|^2=N^2\mp2N+3$. Orthogonal projection **before squaring** gives outside energy $a^6 e^{-2\kappa t}Z^2/16+O_B(a^7)$. The loss from the carrier pair alone is twice as large to this order. On the ball the weight in $W_N$ is $\kappa$ at the carrier, $\kappa+O(1/N)$ at the other retained pair, and all remaining modes there together have energy $O_B(a^8)$. Thus, for the difference of expectations (second law minus first), setting $G(t)=\Delta\mathbb E[Z(t)^2]$,
$$
 \Delta E_{\le N}(t)=-a^6 e^{-2\kappa t}G(t)/16+O_B(a^7)+o_N(1),
 \qquad
 \Delta W_N(t)=\kappa\,\Delta E_{\le N}(t)+O_B(a^8)+o_N(1). \tag{27}
$$
These errors apply at fixed positive times and in $L^1_t$ from time zero. At zero the actual initial ball energies agree exactly by covariance matching. By the estimates of Section 7, $G\ge-C_T/d$ throughout, and $G(t_*)$ is bounded below by a positive constant for large $N$ (restrict the defining integral to $[t_*/2,t_*]$). Thus the integral in (25) cannot cancel the leading endpoint gap. First take $a$ sufficiently small, then $N$ sufficiently large. The two experiments force a nonzero fixed error both for the radial energy and for (25). Replacing $[T/2,T]$ by $t_*$ in (24) is also justified by the pointwise replacement above.

## Moment lower bound, including homogeneous experiments for spectral outputs

Use the shear and laws (21)–(22), with maximum moment degree $j=o(N)$. In the ball $|p|\le N$ the shear component cancels between laws by equality of its expected energy (one may increase $j$ to at least two). The fast component in the ball consists precisely of the carrier pair, of expected energy
$$
 \frac{a^2}{4}\mathbb E\left|\int f(x,t;c)\,dx\right|^2 .
$$
The atom at zero under $P$ contributes $a^2e^{-2\kappa t}/(4Z)$. The continuous parts contribute $o_N(1)$ at every fixed positive time. Indeed on $|c|\le1/\sqrt{N(j+1)}$ use the mass estimate of Section 6. On the rest apply its oscillatory-integral estimate with just one amplitude and $c'=0$, and use the $O(1/N)$ shear error. The same bounds hold on any compact positive-time interval. Uniform boundedness controls the time integral near zero.

The resulting carrier difference (law $P$ minus $Q$) is positive to leading order. Its contribution to the integral in (25) has that same sign to leading order because its weight in $W_N$ is exactly $\kappa$. Initial energies match. This proves both moment lower bounds. The argument in (21) also separates the centered stress at a fixed time by choosing $b$ sufficiently small. For the **spectral and transfer** lower bounds only, translate each realization by an independent uniform spatial shift to obtain homogeneous laws. Initial moment matching survives averaging and translations preserve all modal energies and (25). This last observation makes no isotropy claim and does not transfer the spatial-reading obstruction to arbitrary adaptive probes on homogeneous laws.

