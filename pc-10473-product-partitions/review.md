# Scope and internal checks

| Potential failure | Test and outcome |
|---|---|
| Orthogonal product set smaller than a basis | For each model every nonzero product is normalized factor by factor. The counts are $mn$. Integer dot products check all 630, 1128 and 14196 unordered pairs respectively. |
| Grouping both lists by the same indices | The first list alone in §2 has maximum orthogonal sublist size eight, irrespective of the grouping on the second side. The second list can be assigned its original nine contexts. |
| Confusing a repeated local ray with one index | Each occurrence yields a separate index. Even if supports coincide, only two orthogonal vectors fit on such a pair. Both signs on four disjoint pairs realize eight. Exact search on the occurrence graph agrees. Without mixing, nine are possible. |
| Treating the 13-ray qutrit set as a parity proof | The obstruction in §4 is to a three-colouring. After permuting colours on the coordinate axes, there are eight choices left on the three pair contexts. Each leaves one full sign ray with all colours forbidden. The code also checks the completed contexts and their multiplicities. |
| Two nonzero terms in a cross-block inner product could cancel | In §3 the intersection condition limits the overlap to one coordinate. In §5 distinct absolute entries of a reflection column exclude cancellation against either sign. The program checks every such overlap. |
| Extra dimensions could repair an obstruction | In §6 extra first dimensions are a direct summand. Extra second dimensions in the four-level example use the reflection basis. Each original obstructed vector still cannot occur in a first basis. |

Section 2 alone refutes the universal implication. The additional examples and dimension ranges give more information. The smallest offending dimension pair, local distinguishability, and the maximum number of mutually unbiased product bases are separate questions. There has been no independent mathematical review.
