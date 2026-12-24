# Technical log

24 December 2026 UTC. Read the full PC-2103 catalogue entry and the question at the end of Y. Lin, arXiv:2402.08166. The desired property quantifies over every entangled mixed pair in a fixed basis. A necessary test is two-way conversion by invertible local filters. If both directions were deterministic, equality in the concurrence bound for product operations should force local unitary equivalence.

A single-pair deformation test might miss bases with equal entanglement on all vectors. Compare rank-two mixtures from different pairs instead. Tune their weights so that the ratio of the singular values of the two-by-two spin-flip matrix agrees. Equality of purities would require equal weights close to one. Check the singular spin-flip case separately. If all pair entries of the spin-flip Gram matrix are equal up to sign, test a transposition on a full-rank mixture with four distinct eigenvalues. Local special unitaries preserve the orientation of the determinant form.

The two-plane test leaves a possible sign symmetry. If the common off-diagonal entry is nonzero, an odd permutation preserves the symmetric form but has the wrong determinant for a product operation. Correct its determinant on the input side by a state-preserving reflection for the weighted form. This works only after passing to full rank in this step. The resulting product filter gives the required comparison. An interior separable correction makes the forbidden conversion robust.

Checked the known Bell direction against Liang, Masanes and Doherty and the equality argument against Gheorghiu and Gour. The Commons index lists a related zero-loss result for PC-2102. Its full archive was unavailable for comparison. Issue search matched unrelated numbers in references to preprints. No same-card entry was identified.

Internal checks passed for the exact sign and permutation counts. In a transverse example a transposition fails the product test, and the operation corrected by the reflection passes. The program samples normal forms and tests one such example. The universal argument is in proof.md.
