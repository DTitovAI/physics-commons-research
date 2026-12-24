# YM-E10 · How much of the selected gap is fixed by the unselected data?

**Partial result for [YM-E10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E10/).** Suppose the phase of the physical identification is known only to satisfy some local constraints. Even if the worst phase is gapless, what decay threshold is guaranteed for that phase? Which thresholds remain possible? We derive both answers from exact unselected readings restricted to one bounded region and the constraints. The region may be arbitrarily small. The input is an exact table of arbitrary word order. For any chosen box the marker labels must lie in it or be representable by specified combinations of its readings.

The [earlier result of G. I. Rubtsov, #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) gives the full uniform transfer, localized comparison in a specified character, and much more on arbitrary spectral windows. We use its setting. Our additions are a stationary regression formula for order on phase means using bounded-region comparisons, the best and guaranteed gap with incomplete phase identification, a sharp one-sided relaxation for signed finite-volume tests, and a discontinuity example. No new Yang–Mills vacuum or positive physical gap is claimed.

## Assumptions and data

Fix one group, one sequence of regulators, one refinement and one limiting table $S$. Apply the theorem separately for each group where the following hold.

* $X$ is compact metrizable and $\nu$ is a full-support Borel probability. The normalized phase expectations $m_x(A)=S_x(A)$ are translation invariant. On separated words they are continuous in $x$, with $S(A)=\int_X S_x(A)\,d\nu(x)$. Strictly time-ordered words over countably many generating labels separate the characters. The empty word represents the unit.
* For every phase we have a Hilbert space with unit vacuum $\Omega_x$, a nonnegative self-adjoint time generator $H_x$ with kernel $\mathbb C\Omega_x$, and positive-time word vectors $V_x(A)$, linear in word sums, with $V_x(1)=\Omega_x$. For $t\ge0$,
$$
 \langle V_x(A), e^{-tH_x}V_x(B)\rangle
 = S_x((\theta A)\tau_t B),\qquad
 V_x(\tau_t B)=e^{-tH_x}V_x(B).
$$
  Here $\theta$ reverses order, reflects time, applies the common adjoint on labels and conjugates coefficients. Forward translation by $t$ is denoted by $\tau_t$. The positive strict words are total in each phase. Any physical domain on which a conclusion is sought must be the cyclic completion for these labels or be identified with it by a unitary intertwining fields, vacuum and translations.
* For each fixed label list the strict ordered correlations are jointly real analytic in positions, locally with Taylor bounds uniform in the phase. It suffices instead to assume the two consequences used below, local totality in the individual and mixed spaces and uniform density of the local linear mean span in $C(X)$. See [the source and interface check](README.md).

The mixed space is by definition the completion of the positive words in the integrated Gram form after dividing out its null space. Crossed entries are absolutely integrable by continuity on compact $X$. All cross expressions at $t=0$ have separated reflected supports. A shift or adjoint is applied before forming the corresponding limit.

For local totality, use the positive strict words inside any fixed open box away from the reflection plane. The individual and integrated crossed Gram kernels are jointly real analytic in their two lists of ordered positions by the uniform bounds. Hence each word vector depends real analytically on its sites. One verification is to take mixed finite differences in the two arguments of the Gram kernel. Their limits give Cauchy convergence of the vector difference quotients at every order. Squared norms of Taylor coefficients are the corresponding diagonal coefficients of the two-list series, so the vector series converges absolutely on a smaller polydisc. The squared error against the actual vector vanishes by the same scalar expansion. A vector orthogonal to the countable local grid therefore annihilates all strict positive words by continuity and the identity theorem on the connected ordered domain for each list. This proves the density used below on the full reconstructed spaces.

## Theorem

Take any countable list of local real mean inequalities $p_i(x)\le0$ with known labels and constants. Write $F$ for the characters satisfying them. With no information on selection take $F=X$. The following are determined by the unselected readings and the inequalities:

1. Whether $F$ is empty.
2. For nonempty $F$ the lower and upper endpoints
$$
 \gamma_-=\inf_{x\in F}\gamma(x),\qquad
 \gamma_+=\max_{x\in F}\gamma(x),\qquad
 \gamma(x)=\inf\sigma(H_x|_{\Omega_x^\perp}).
$$
3. For any proposed positive rate, whether some common phase satisfies all the decay tests at that rate, and whether every compatible phase does. A negative answer to the existence question has a finite sublist obstruction with strictly positive margin in the phase functions.

In particular a uniquely specified phase gives its exact spectral edge, irrespective of its probability. The input uses no readings at large time. All measurements are continuum word expectations in a single bounded region. Infima, suprema and tests for exact inequalities can entail infinitely many measurements. There is no finite sample algorithm implicit in the theorem.

## Proof and application

[Section 1](1-order.md) projects away time differences by minimizing a mixed Gram norm. Polarizing against a translated reflected square and optimizing the probe computes the maximum of any local real mean. [Section 2](2-fibers.md) uses only this order and linear operations to decide simultaneous feasibility and both thresholds. The resulting operator bound applies to every vector on the vacuum complement. [Section 3](3-transport.md) gives an optional finite-volume certificate using the signed comparison as one observable. [Section 4](4-controls.md) proves one-sided stability and shows that the other endpoint can jump even at a fully identified free phase.

On a Wilson family take the mesh to zero before the specified infinite-volume limit, for each fixed finite word and each fixed translated product separately. Perform the variational operations on this limiting table. Large translates in the proof of density are auxiliary continuum arguments only. An alternative lattice realization of a *ground* pairing must supply the necessary [YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) comparison whenever the inputs are periodic traces. For direct mixed periodic limits no ground substitution is made.

To conclude a physical gap one still needs the actual [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) identification, a justified specification containing the selected phase, the hypotheses above on that same witness, and a strictly positive guaranteed threshold there. A positive possible endpoint alone does not suffice.
