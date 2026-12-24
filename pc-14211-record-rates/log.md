# Development log · 24 December 2026 UTC

Zurek's Section 4.2.3 estimates the change in redundancy from the unused entropy capacity of a site. The earlier non-ideal-environment analysis tests qubits. Here the pointer entropy increases, the information deficit stays fixed, and the very same controlled unitaries must work for both initial bath states.

The first idea was to put one typical subspace on the fragment and to apply a coding theorem. Decoding every pointer label would require more information than the requested threshold. A highly unequal prior makes this distinction quantitative. Instead, split the entropy at each label's self-information. Conditioning the average of other outputs on a fixed label needs only pairwise independence. The binary-test argument permits a deterministic estimate before taking expectations. A separate bound on the complementary sites controls coherence.

A flat prior with perfectly balanced active sites gives a pure threshold with an extra factor 1 minus the deficit. This would violate the stated calibration. Use one heavy label and many light ones to realize the calibration at fixed deficit. Then choose one array of qutrit permutations with two starting spectra differing only in which basis vector receives the large weight. The record rate tests whether the channel balances the whole input or just the pure input.
