# Signed flux, sampling and the limits of the counterexamples

Use the notation of [the construction](construction.md). All lengths here are initially in the coordinates of (1).

## 4. The signed third law survives in both examples

Write the rare-branch increment as $X_r=L+Q$ for the low and high parts. The mean of $L^3$ vanishes after angular integration by $t\mapsto-t$ at fixed $z$. Given $x,z,t$, $Q$ is a first harmonic of $s$, so its first and third moments in $y$ vanish. Thus only $3LQ^2$ contributes. The phase average is
$$
 \langle Q^2\rangle_y =
  2 H^2 (z-t)^2 P^2(x)[1-\cos(Nr(z+t))] + O(H^2(r+N^{-1})).
$$
Multiplying by $3H^2r\,tzV_*'$ and integrating, use
$$
 \langle tz(z-t)^2\rangle_\theta=-1/4,\qquad
 \langle V_*'P^2\rangle_x=-\langle V_*DV_*\rangle_x=-l_N .
$$
The oscillatory term vanishes after division by $H^4r$ by the same angular argument as in (4). The error after multiplication by $\rho$ is $o(r)$ because $\rho H^4$ stays bounded. The signed third moment of the common branch is $o(r)$. Therefore
$$
 \mathbb E X_r^3 = \tfrac32\rho H^4 l_N r + o(r)
                = (\tfrac32+o(1))r .                          \tag{5}
$$
This calculation does not use the signed law as a postulate. It also explains the difference from the absolute third moment. The standard inverse-flux signature can be carried by a mixed term, while the dominant contribution to the absolute moment cancels in the signed statistic.

The steady family can equivalently be written at fixed injection length on a growing square. Use $x'=Nx$, $t'=N^{2/3}t$, $u'=N^{1/3}u$, $f'=N^{-1/3}f$ and pressure scaled by $N^{2/3}$. Both drag and viscosity in the primed units are $N^{-2/3}$, energy input remains 1 and the force is supported at wavenumbers from 1 to 4. The conventional drag length $(\epsilon_{\rm in}/\alpha^3)^{1/2}$ is then $N$. This change of units preserves the normalized law, the signed third law and within-window log slopes. It does not turn the family into a single fixed random forcing prescription.

## 5. What if the core also has a well-controlled third absolute moment?

There is a second, conditional obstruction. It does not require that a rare branch carry any significant fraction of the flux.

Suppose a reference family with the given $\alpha=1$, $\nu=N^{-2}$, forcing band $[N,4N]$ has unit mean input, an inverse flux plateau and
$$
 c_p r^{p/3}\le \mathbb E|X_r|^p\le C_p r^{p/3}
$$
on $[N^{-b},N^{-a}]$, $0<a<b<1$, for the orders used below. Let $p_0\ge3$, $q>p_0$ with $bp_0<aq$. Choose $bp_0/3<\theta<aq/3$. With probability $N^{-\theta}$ replace a draw by a uniformly translated, rotated steady shear $u=(0,\sin Nx)$ with $f=2u$. This is an exact solution since advection vanishes and $1+\nu N^2=2$. Its input is exactly 1. Its mean nonlinear transfer is zero, and each absolute increment moment tends uniformly to a positive constant, by the angular phase averaging in §3. Its signed third moment is zero.

The mixed law has the same mean power, the same leading flux and the same leading moments for all orders through $p_0$ at which the reference assumption holds. At order $q$ the shear instead dominates throughout, yielding slope zero. Every moment of its velocity and force is bounded on the added branch in these units. Even the total variation change of the law of the force tends to zero. The construction changes that law with the scale separation. A prescribed, immutable stochastic drive or an ergodic selection rule could prevent this step.

Thus if a conventional family with normal scaling exists through high orders, convergence and uniform integrability through some fixed lower order still cannot enforce the next high-order exponent in the broader class allowing changes of forcing law. This argument is conditional on its reference family. The two examples in §§1–4 are unconditional.

## 6. A sufficient assumption for ordinary scaling

Here is the positive counterpart when the inverse-flux law (5) is available. Let $A_r=\|X_r\|_2>0$ and $Z_r=X_r/A_r$. If $Z_r$ converges in law to $Z$ with $\mathbb E Z^3>0$ and the family $|Z_r|^m$ is uniformly integrable for some $m\ge3$, then
$$
 A_r\sim (3r/(2\mathbb E Z^3))^{1/3},\qquad
 \mathbb E |X_r|^p\sim
 \mathbb E|Z|^p (3r/(2\mathbb E Z^3))^{p/3},\qquad 0<p\le m .
$$
Indeed all moments displayed for $Z_r$ converge by truncation and $A_r^3\mathbb E Z_r^3$ is the signed third moment. The conclusion extends to every fixed order if the hypotheses hold at arbitrarily high orders. The issue is to get such tail control and nonvanishing limiting skewness from the dynamics, or else to derive the physical anomalous law. The mixture examples show why an apparently stable central distribution is insufficient.

## Interpretation

The counterexamples concern sufficiency of the statistical and forcing-band assumptions in [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3133). They have a plateau of **net** inverse flux. The transfer carrying most of the power is strongly nonlocal. In the first construction individual realizations are steady and the ensemble law has more than one invariant component. The [time-dependent](ergodic.md) and [matched](matched.md) versions remove the latter limitation. Their rescaled support bands are respectively $[1,10]$ and $[1,16]$. In the explicit families, the injection per realization is not uniformly bounded and large-order prefactors depend on $N$. A model requiring a local cascade, a particular forcing distribution and a representative ergodic turbulent state poses a narrower problem. We make no prediction of its actual exponents. The [circulation and increment comparison](circulation.md) applies independently of these examples.
