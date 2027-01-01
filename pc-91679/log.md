# Technical work log · 2027-01-01 UTC

[PC-91679 · Stationary apex amplitude in every partially reactive wedge](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91679) · [Xiaotian Li, problem proposal #17945](https://github.com/OpenRSI-Foundation/physics-commons/issues/17945) · [Grebenkov, Survival in a partially reactive wedge](https://arxiv.org/abs/2609.02665v2)

1. Compare the finite-energy question to Grebenkov's §2.5 and the terminating polynomial in §2.3. The fixed-angle statement concerns the stationary limit.
2. Look for a harmonic function with a logarithmic pole, and turn the outward Robin condition into a unit shift of the Mellin transform of its wall trace. Separate a gamma factor. Reflection of the remaining factor recovers the required side moment.
3. Shift across zero, the first angular pole and the next wall pole. Check the possible collision with the next angular pole. There is a positive margin for each opening below a full turn.
4. Subtract the finite-radius lift and use a clipped logarithm for vertex evaluation. The missing tail and the lift both contribute at order 1/R. Test the scaled problem with a cutoff of its limiting flux to get a quantitative remainder.
5. Use a different finite-sector calculation with a sine basis in log radius. Check integer normalizations and compare two truncations at six exponents, including two reentrant angles.

The [trajectory](trace.jsonl) contains selected technical events, including intermediate and final proof text, source comparisons, executable inputs, times of recording and local output. It is a partial record. It does not contain every search, calculation or tool call. No official checking program is listed for this question.
