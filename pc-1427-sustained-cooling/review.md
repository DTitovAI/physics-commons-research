# Internal review · PC-1427

| Test | Finding |
|---|---|
| Autonomous, periodic and general drives | A common reachable support vector for the full channel yields strict trace-distance contraction on each positive period. No uniform contraction over all periods is used. The resonant phase drive gives constant limiting populations throughout its cycle. The upper bound assumes only an eventual strict improvement, which is implied by a larger lower limit. |
| Bath and norm conventions | The two block magnitudes share the operator norm via a maximum. A diagonal shift was excluded in the resource definition. The dephasing rate of a coherence differing on both sites is the sum of the two rates, with the factor 1/2 in the generator. |
| Try a second drive at no extra norm cost | The pair current can have either sign in the driven system. A single-current time-average bound leaves it uncontrolled. In §4 the weight removes that term for small reference total excitation. Above one half, the coupled radius inequalities prevent a sustained reversal large enough to improve the floor. Transient cooling improvements are compatible with this result. |
| Negative polarization and unequal losses | At negative even polarization one cannot divide by it, or replace its absolute value by the full radius in a negative term. The positive part of the forcing bounds it with the correct sign. The odd radius supplies a strict factor below one since both bath rates are positive. |
| Boundary values | The first case includes equality at one half. The second uses strict $y_*<p$, also at $p=1/2$. The result at resonance agrees for both classes. The weak-noise expansion holds at fixed positive helper rate, with no joint limit asserted. |
| Direct checks | The program evaluates the original four-state complex master equation at 216 exact stationary matrices. It checks positivity by both block determinants, the driven rate formula at resonance and the optimal helper loss. A further 2,000 rational tests check the identity before time averaging in both cases. They do not establish the universal bound. |

The shared stationary exchange occupations are not claimed as a new result. The main question for review is the upper bound in §4 when the second drive is active. The full optimization here is specific to the allowed interactions.
