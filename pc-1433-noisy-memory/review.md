# Internal review · PC-1433

| Test | Finding |
|---|---|
| Equal plant resources | Both policies start with a ground interface qubit, and can choose the same exchange angles and phases. Neither may drive the plant between contacts. Only the classical law can retain a measurement result. Permitting a separate record on the coherent side would defeat the memory restriction. |
| Arbitrary coherent pre- and post-processing | Displacement of the Bloch ball may affect occupation but cannot transmit a trace-zero signal. Linear contraction on all Pauli directions controls the exchange matrix element, including after rotations. The independent Choi minor gives the population price, saturated by attenuation. |
| General classical instruments | The first qubit is discarded after measurement. Its POVM determines the conditional plant state. All preparation and later classical processing are included in the optimal conditional reply. The common optimal read angle is proved before averaging, which is essential for allowing outcome-dependent strengths. |
| Nonprojective measurement and bias | Summing the conditional improvements directly would mishandle rare outcomes. The homogeneous bound in §4 uses unnormalized weights, including unequal diagonal entries of each effect. Equality is attained with two opposite signs. |
| Crossover and endpoints | Positive delay, finite rates, nonzero angles and nonzero input excitation ensure strict inequalities. The extrapolated zero-transmission limit, the plateau and the controller restricted to phases are distinguished. The accessible interval example is hypothetical, not experimental data. |
| Reproduction | The check propagates complex density matrices through independent plant and memory channels. It tests both attaining laws and tries random nonoptimal policies with variable settings, including general rank-one effects and intermediate rotations. It verifies the example by exact rational differences, and tests the double crossing in the restricted variant. The optimization proof is analytic. |

One may have different optima if the thermal preparation, actuator range, delay or coherent memory capacity is changed. No hardware survey or laboratory demonstration is part of the result.
