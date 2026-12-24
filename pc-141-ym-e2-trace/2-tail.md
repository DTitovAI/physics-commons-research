# Part II. Two positive tail formulas at separated points

## 1. Variables and hypotheses

Use the stress assumptions of [Part I](1-shells.md) and a nonzero centered trace. Work after taking continuum and volume limits and choosing a single vacuum sector. All two-point functions are connected, at spatial separation zero and Euclidean time separation $a>0$. Use $\eta=\mathrm{diag}(1,-1,-1,-1)$ and define the following pairs by imaginary-time continuation of the Minkowski components, or equivalently the positive-energy translation $e^{-aH}$ between them.

$$
 G(a)=\langle\Theta,\Theta\rangle_a,\qquad
 B(a)=-\langle T_{00},\Theta\rangle_a,\qquad
 P(a)=\langle T_{00},T_{00}\rangle_a .
$$

Here $\Theta=\eta^{\mu\nu}T_{\mu\nu}$ after centering. Wick conventions changing the signs of both $T_{00}$ and the trace give the same $B$. The displayed minus sign matters. Point expressions stand for smooth separated kernels. A point field applied at real time is never assumed to be a Hilbert vector.

We prove
$$
 \boxed{\ \int_a^\infty t^3 G(t)\,dt=a^4 B(a),\qquad
 \int_a^\infty t^3(t^2-a^2)G(t)\,dt
          =\frac65a^6 P_{\mathrm{sc}}(a)\le\frac65a^6 P(a).\ }        \tag{4}
$$
The subscript means the **timelike scalar part** of the energy density pair. Both identities exclude all contact terms. The second formula bounds a higher weighted tail by **one** finite local reading without assuming infrared regularity of a spectral density.

## 2. Positive decomposition and proof

On a timelike shell $p^2=s=m^2>0$ the rest-frame tensor has only spatial entries by conservation. Its trace and traceless parts are orthogonal for the invariant positive two-point matrix by rotations. Thus the scalar polarization in general coordinates is proportional to $p_\mu p_\nu-s\eta_{\mu\nu}$ with trace $-3s$ and $00$ component $|\mathbf p|^2$. Equivalently the scalar projection of $T_{00}$ is $-|\mathbf p|^2\Theta/(3s)$ on this orbit. This is the usual stress spectral decomposition, for example [Karateev (3.51)](https://arxiv.org/pdf/2012.08538). It applies measure by measure. One may use the sum of the component diagonal measures as a control measure on compact mass bands inside the timelike cone, disintegrate over $s$, and use covariance along each orbit. More explicitly, conjugating the matrix measure by the inverse of a smooth standard boost to rest makes its trace a Lorentz-invariant measure, since the residual action is by rotations. The conditional shell measures are multiples of the invariant measures by uniqueness, with the multiples absorbed into the mass measure. Equivariant matrix densities can be averaged as in Part I §3 (first impose covariance for a countable dense subgroup and extend weakly by continuity). No density in $s$ is required. The null orbit has zero trace by Part I. A null contribution to $P$ may remain.

Write $d\alpha(s)=d\rho(s)/(9s^2)$ on $s>0$. In the normalization of Part I put
$$
 F_j(a,m)=\int_m^\infty (E^2-m^2)^{j+1/2}e^{-aE}\,dE,\qquad j=0,1,2.
$$
Angular integration gives $d^3\mathbf p/(2E)\mapsto 2\pi\sqrt{E^2-m^2}\,dE$. Therefore
$$
 (G,B,P_{\mathrm{sc}})(a)
 =2\pi\int_{s>0}(9s^2 F_0,3s F_1,F_2)(a,\sqrt s)\,d\alpha(s).      \tag{5}
$$
The remainder $P-P_{\mathrm{sc}}$ is nonnegative. Since $P(a)$ is finite and $F_2(a,m)$ has a positive minimum on each bounded mass interval, $\alpha((0,b])<\infty$ for every finite $b$. This is where the inverse-square moment near zero comes from. The argument can first be made on bounded bands away from zero and then extended by monotonicity. In particular there is no cancellation of divergent positive terms.

For $j=0,1$ differentiation and integration by parts give
$$
 \frac{d}{da}\big(a^{2j+4}F_{j+1}(a,m)\big)
   =-(2j+3)m^2a^{2j+3}F_j(a,m).
$$
Indeed differentiate $E(E^2-m^2)^{j+3/2}$ in the $E$ integral and use $E^2=(E^2-m^2)+m^2$. At each fixed $m>0$ the boundary term at infinite time vanishes. First integrate at fixed $m$, then use Tonelli. The $j=0$ identity gives the first part of (4). Writing $t^2-a^2=\int_a^t 2u\,du$ makes the second integral $2\int_a^\infty u^5 B(u)\,du$. The $j=1$ identity gives the factor $2\cdot3/5$. Integrating a mass-zero $F_2$ with a discarded boundary term would give a false equality. This explains the restriction to $P_{\mathrm{sc}}$.

The constant $6/5$ in the inequality is optimal under these general stress hypotheses. The massive scalar polarizations saturate the formula. Even for an actual translation generator take the canonical massive field with the linear conserved improvement in Part I §5. The one-particle term is purely scalar and its $P(a)$ contribution grows as $c^2$, whereas the orthogonal two-particle contribution is independent of $c$. At fixed $a$ its ratio in (4) approaches $6/5$ as $|c|\to\infty$. This optimality statement does not vary the calibrated Yang–Mills tensor.

## 3. A normalized large-time bound

For $u>a$, monotonicity of $G$ and integration on $[a,u]$ give
$$
 G(u)\le\frac{72\,a^6P(a)}
 {5(u^2-a^2)^2(2u^2+a^2)} .                                     \tag{6}
$$
Indeed the integral of the weight is $(u^2-a^2)^2(2u^2+a^2)/12$. Also $\int_{2a}^\infty t^5G(t)\,dt<\infty$ by (4). Integrating on $[u/2,u]$ shows $u^6G(u)\to0$.

Take a nonzero nonnegative smooth compact test in positive time with $\tau\ge\tau_*>0$. Let $R$ be the maximum over two points of its support of the Euclidean length of $(\tau+\tau',x-x')$. Euclidean invariance makes the point trace pair $G$ of that length. The reflected norm is at least $\|f\|_1^2G(R)>0$ and the translated pair is at most $\|f\|_1^2G(t+2\tau_*)$. Hence with $u=t+2\tau_*>a$,
$$
 \boxed{\quad 0\le\frac{G_f(t)}{G_f(0)}
 \le \min\left\{1,\frac{72\,a^6P(a)}{5G(R)(u^2-a^2)^2(2u^2+a^2)}\right\},
 \qquad\frac{G_f(t)}{G_f(0)}=o(t^{-6}).\quad}                     \tag{7}
$$
The two inputs $P(a),G(R)$ are finite readings in that phase. Their numerical ratio is not supplied. For example the product of the bump in Part I §5 centered at time 2 and a spatial bump in the unit ball allows $\tau_*=1$, $R=\sqrt{40}$ as an upper bound, and $a=1$ in fixed units. The estimate needs neither a spectral gap nor a fit to a particular spectral shape.

## 4. A local comparison for the exact threshold

Let $M=\inf\{\sqrt s:s\in\operatorname{supp}\rho\}$. Because the point kernel sees all momenta, the energy law of $G$ has lower edge $M$. Then
$$
 \boxed{\quad\lim_{a\to\infty}\frac{G(a)}{a B(a)}=M.\quad}        \tag{8}
$$
In particular $M\ge c>0$ follows from $G(a_j)\ge c\,a_j B(a_j)$ on **any** unbounded sequence $a_j$. Conversely for every $0<c<M$ it holds eventually. Both correlators in this test are taken at the **same** separation. Only the ratio is used. The statement handles a continuum edge as well as a pole.

In fact the first identity in (4) gives
$$
 \frac{aB(a)}{G(a)}=\int_0^\infty (1+u/a)^3
                        \frac{G(a+u)}{G(a)}\,du.
$$
After exponential tilting at $a$ the energy distribution concentrates at its lower edge. To see this, start from the finite tilted measure at some $a_0>0$. Compare the weight above $M+\epsilon$ to the positive weight below $M+\epsilon/2$ after the additional tilt. The ratio tends to zero exponentially. For each fixed $u$ the integrand thus tends to $e^{-Mu}$. For $M>0$ use domination by $(1+u/a_0)^3 e^{-Mu}$ to obtain $1/M$. For $M=0$ Fatou gives divergence. This proves (8) in both cases. A derivative check is $G/(aB)=-d\log(a^4 B)/da$.

An equivalent test uses only an upper bound $B(a_j)/G(a_j)\le C/a_j$. A bound by a small constant is insufficient. The comparison requires control at genuinely unbounded separations. It cannot be inferred from finitely many favorable ratios. A one-sided error certificate at each $a_j$ may use a lower estimate on $G$ and an upper estimate on $B$ after all required limits in the chosen phase.

## 5. Exact power costs for a signed compact test

Let $\ell$ be the total degree of the first nonzero homogeneous term $Q$ at the origin of $A_f(z,k)$. This order is finite by analyticity for every nonzero test. For $p>2+2\ell$,
$$
 \int_1^\infty t^{p-1} G_f(t)\,dt <\infty
 \quad\Longleftrightarrow\quad
 \int_{(0,1]} s^{-(p-2-2\ell)/2}\,d\rho(s)<\infty .                 \tag{9}
$$
Here we exclude a scalar atom at zero as in Part I. Compact support in positive time makes the smeared energy law finite. The part with energy bounded away from zero is harmless. Close to zero, the time integral against $e^{-tE}$ is bounded above and below by positive constants times $E^{-p}$, by the substitution $u=tE$. On $E^2=|k|^2+m^2$, $|A_f|\le C E^\ell$ for small $E$. For small fixed $b$ the shell integral over $m\le E\le b$ is thus bounded by a constant times
$$
 \int_m^b E^{1+2\ell-p}dE\le C_p m^{2+2\ell-p}.
$$
For a lower bound scale $k=mv$. The polynomial $Q(\sqrt{1+|v|^2},v)$ is nonzero on some bounded open ball, with modulus bounded away from zero on a smaller ball. Otherwise homogeneity forces $Q$ to vanish throughout the open timelike cone. Taylor expansion is uniform on this smaller ball. For all sufficiently small $m>0$ the modulus of the transform there is at least $c m^\ell$, the energy is comparable to $m$ and the shell volume is a positive constant times $m^2$. This gives the matching lower bound, proving (9). The argument includes a leading polynomial divisible by $z^2-|k|^2$.

In particular (5) makes (9) true at $p=6+2\ell$. Positivity gives $G_f(t)=o(t^{-6-2\ell})$ by integrating over $[t/2,t]$. This conclusion uses the order at the four-dimensional origin, not the order on a fixed massive shell.
