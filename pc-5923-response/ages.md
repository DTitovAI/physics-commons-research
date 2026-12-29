# The rapid-response power split at fixed, finite drive

All equation numbers without a letter refer to the [main paper](proof.md). We now allow **any fixed impulse amplitude** $A>0$ and take a different limit from linear response. This supplement proves a matching upper bound on the field drain by resolving the time since the last injection. It also controls the contribution from all the unforced electric modes together.

## A. Statement

Fix $\sigma,L,m_*,h,\beta,A$ and the mark laws of (2), $0<h<1$, $\beta>3$. Start the full equation (1) from $M$. Keep $\nu\ge0$ fixed and let $r\to\infty$ with $\omega=\alpha r$, $\alpha>0$ fixed. The guide field can be taken as large as desired for each $r$. Use the same realization of the pulses throughout. Define

$$
 c=(1+\alpha^2)^{-1},\quad I^2=\tfrac35 A^2\mathbb E(1/d),\quad
 \Delta=K-K_M,\quad [v]_T=\frac1T\int_0^T\langle v(t)\rangle\,dt .
$$

Then almost surely

$$
 \big(r\mathcal P_T,\ r\mathcal Q_T,\ r^2[\Delta]_T\big)
 \longrightarrow I^2\big(c,\ \alpha^2 c^2,\ c^2\big). \tag{A1}
$$

Here and below convergence of $V_{r,T}$ to $V$ means $\lim_{r\to\infty}\limsup_{T\to\infty}|V_{r,T}-V|=0$. In particular

$$
 \mathcal Q_T/\mathcal P_T\longrightarrow \frac{\alpha^2}{1+\alpha^2},
 \qquad r^2\|(1-\Pi)z\|_T^2\longrightarrow0 . \tag{A2}
$$

No stationary limit at a prescribed finite $r$ is assumed. The power itself decreases like $1/r$. At $\alpha=10$ the limiting fraction is $100/101$. By varying the fixed ratio, the supremum of the limiting fractions is one. This is an open, rapidly replenished plasma. It does not describe the removal of the reservoir.

It suffices to take integer $T$ since at fixed $r$ the unscaled extra integrals over a fraction of a period are bounded by §2. The strong law is used only for pulse integrals independent of $r$, including the countably many duration thresholds below.

## B. Control of deviations without a spatial derivative of the distribution

By the entropy argument in §2 and comparison with the Gaussian translated by the local drift,

$$
 \sigma^2 D_{\rm KL}(f\Vert M)\le\Delta,\qquad
 \langle j^2/n\rangle\le 2\Delta .
$$

Use zero on zero-density sets. For $V=\sqrt{2(\Delta+W)}$, energy balance therefore gives $V'\le\|F\|_\infty-rV/2$ by a regularized square root. In particular, with the time norms of the main paper,

$$
 V(0)=0,\quad \sup V\le 2A/(1-e^{-r/2}),\qquad
 \|V\|_T\le 2\sqrt2 I_T/r . \tag{A3}
$$

The last inequality is Young's inequality on $[0,T]$ because $\|F(t)\|_\infty^2=2\langle F(t)^2\rangle$. Thus $\|E\|_T\le\omega\|V\|_T$ remains bounded.

Here is a useful pressure estimate. For any density $q$ of mass one with $S(q)\ge S(M)$ put $x_q=\sqrt{2(K_q-K_M)}$. For real $\psi$ of spatial mean zero and $|\psi|\le1$,

$$
 |\langle\psi\int u^2 q\,dv\rangle|\le 5\sigma x_q+2x_q^2. \tag{A4}
$$

Indeed, for $0\le s\le 1/(4\sigma^2)$ the log moment of $\pm s\psi u^2$ under uniform space and $M$ is bounded by $9s^2\sigma^4$. The linear term vanishes. The exponential remainder costs at most $s^2\mathbb E_M[u^4\exp(u^2/(4\sigma^2))]/2=3\cdot2^{5/2}s^2\sigma^4/2$. The entropy inequality bounds the left side by $x_q^2/(2\sigma^2 s)+9s\sigma^4$. Take $s=x_q/(4\sigma^2(\sigma+x_q))$ and use continuity at zero.

Each nonzero Fourier pressure coefficient satisfies (A4) by choosing the phase of the real test. Use this in (7) instead of the rough bound $B^2$. The projected derivative of the pressure and the quadratic field term then have time-space norm at most

$$
 \sqrt{2m_*}\,\ell(5\sigma+\tfrac52\sup V)\|V\|_T ,
$$

since $x_f\le V$ and $\langle z^2\rangle\le V^2$. The last term in $R$ costs at most $2\sqrt{2m_*}\,\ell\sqrt2 I_T\sup V/\omega$ by the same integration by parts as in §2. Thus $\|R\|_T=O(1/r)$ in the iterated sense, with $L$ fixed. The estimate (8) with this new bound and the almost sure boundedness of $I_T,D_T$ for large $T$ gives

$$
 \|rJ-cF\|_T+\|rZ+\alpha c F\|_T\longrightarrow0 . \tag{A5}
$$

It follows that $r\mathcal P_T\to c I^2$ and the forced modes alone contribute $r^2\|Z\|_T^2\to\alpha^2 c^2 I^2$. To bound the unforced modes we need to account for the kinetic excess. The drift of the whole mixture gives only half of the required bound.

## C. Resolve the age of the particles

Write $\tau$ for $r$ times the age since last injection. At time $t$, its law $p_t$ has density $e^{-\tau}$ on $0<\tau<rt$ and mass $e^{-rt}$ at $rt$ for the initial cohort. Conditional on age let $q_\tau$ be the normalized cohort density, averaging over rotations at the prescribed actual fields. Thus $f=\int q_\tau\,dp_t$. Each cohort has entropy at least $S(M)$ by volume preservation and mixing, including the initial one. For a bounded weight $b$ set

$$
 f_b=\int b(\tau)q_\tau\,dp_t,\quad
 (N_b,J_b,S_b)=\int(1,u,u^2) f_b\,dv .
$$

$J_b$ here is a full spatial moment. Put $\bar b=\int_0^\infty b(\tau)e^{-\tau}d\tau$ and $\bar b_t=\int b\,dp_t$. In particular $J_1=j$. Cauchy–Schwarz over ages and space and the cohort drift bound give

$$
 |[J_b G]_T|^2\le 2[\Delta]_T[N_{b^2}G^2]_T. \tag{A6}
$$

Indeed $\int\langle j_\tau^2/n_\tau\rangle dp_t\le2\int(K_{q_\tau}-K_M)dp_t=2\Delta$. This inequality applies to any bounded real test $G$, also time dependent.

Two consequences are important for the force term.

* By Pinsker on each cohort, $\int\langle |n_\tau-1|\rangle dp_t\le V/\sigma$. Hence $\langle|N_b-\bar b_t n|\rangle\le 2\|b\|_\infty V/\sigma$. Also $|N_b-\bar b_t n|\le2\|b\|_\infty n$. The difference $\bar b_t-\bar b$ is bounded by $2\|b\|_\infty e^{-rt}$. Therefore

$$
 [(N_b-\bar b n)^2/n]_T\longrightarrow0.
$$

* Gauss's law gives $\langle nE^2\rangle=\langle E^2\rangle$ by the periodic derivative of $E^3$. Thus for any fixed bounded test $G$, $[(N_b-\bar b n)EG]_T\to0$. To replace $nE$ by $E$ when $G$ has bounded spatial derivative, use $nE-E=\partial_x(z^2/2)$ and (A3). For bounded tests without the field, $N_b$ tends to $\bar b$ in averaged $L^1$, using also $\langle |n-1|\rangle\le V/\sigma$.

These estimates keep the field inside the density-weighted norm until the last step. Small unweighted density error alone would not justify the product limit.

## D. Kinetic lower bound and equality

For $\varepsilon=h/n_0$, integer $n_0\ge2$, define $G=F$ on periods with $d\ge\varepsilon$ and zero on the others. This test and its first space and time derivatives are bounded for fixed $\varepsilon$ (use weak time derivatives). It has only forced modes, is spatially centered and vanishes at all integer times. Write $I_\varepsilon^2=\lim_T[G^2]_T=\lim_T[FG]_T$. It increases to $I^2$. Do not let the cutoff go to zero yet.

Take $b=b_s=(1-e^{-s\tau})/s$ for fixed $s>0$. This weight is bounded, has $b(0)=0$ and satisfies $b'=1-s b$. Direct exponential integration gives

$$
 \bar b=\frac1{1+s},\qquad \overline{b^2}=\frac{2}{(1+s)(1+2s)} .
$$

The age label has speed $r$ in the variable $\tau$. Hence removal at rate $r$ and injection at zero age give

$$
 \partial_t J_b+\partial_x S_b=r j-[(1+s)r+\nu]J_b+N_b(E+F). \tag{A7}
$$

Indeed differentiating the finite-age mixture against smooth tests adds $rJ_{b'}=rj-srJ_b$ to the usual momentum equation with zero injection momentum. The moving initial atom is included. Pair with $G$ to obtain

$$
 (1+s)r[J_b G]_T=r[jG]_T+[N_b(E+F)G]_T+
 [J_b\partial_t G+S_b\partial_x G-\nu J_b G]_T .
$$

The first term tends to $c I_\varepsilon^2$ by (A5). The second tends to $\bar b c I_\varepsilon^2$ by §C and (A5), since the projection of $E+F$ tends in norm to $cF$. The last bracket goes to zero for fixed $s,\varepsilon$. Use (A6) for both current terms. Use (A4) against the centered spatial derivative for each cohort and integrate in age, with $\int x_{q_\tau}^2\,dp_t=2\Delta$.

Consequently $r[J_b G]_T\to c I_\varepsilon^2(2+s)/(1+s)^2$. Meanwhile $[N_{b^2}G^2]_T\to\overline{b^2}I_\varepsilon^2$. Thus (A6) gives

$$
 \liminf_{r\to\infty}\liminf_{T\to\infty}r^2[\Delta]_T
 \ge c^2 I_\varepsilon^2
 \frac{(2+s)^2(1+2s)}{4(1+s)^3}.
$$

The factor is $1-s^2(3+2s)/(4(1+s)^3)$. Take $s\downarrow0$ after the other limits. At no stage in the estimates on the age moments is an unbounded weight required.

Now let $\varepsilon\downarrow0$. Finally

$$
 r\mathcal P_T
 = r^2[\Delta]_T+r^2\|Z\|_T^2+r^2\|(1-\Pi)z\|_T^2
   +r(\Delta(T)+W(T))/T .
$$

All terms on the right are nonnegative. The first two lower bounds already sum to $c I^2$ because $(1+\alpha^2)c^2=c$. This proves (A1)–(A2), including the upper bound on the entire field. No approximation of the distribution by a shifted Gaussian was made.
